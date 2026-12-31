using System.Security.Claims;
using System.Security.Cryptography;
using System.Text;
using Microsoft.AspNetCore.Http.HttpResults;
using Npgsql;
using SequenceAnalyses;
using SequencePlatform.Core;

namespace SequencePlatform.Api
{
    /// <summary>
    /// POST /api/sequences (P4 S4.2b, D2): a private upload, as FASTA or as a ZCWP profile. The body is the file itself, with the
    /// metadata in the query string: a multipart form would go through IFormFile, which buffers anything over 64 KB to a temp file.
    ///
    /// FASTA is read in one pass through <see cref="FastaReader.ReadRecordStreams"/>, and the body is hashed on the way
    /// (<see cref="HashingReadStream"/>). It carries no annotation, so for the kinds <see cref="GeneFinders"/> has a tool for, each record's
    /// genes are predicted from its bases (2026-12-30): those bases are then held in memory until the genes are read, and go to the finder
    /// in memory or, for Prodigal, on its standard input, never to a file. Any other FASTA is profiled as it arrives and never exists as a
    /// string. Only the profile, the gene layer, the hashes and the metadata are stored, as for a download.
    /// </summary>
    internal static class SequenceUpload
    {
        private const int maxNameLength = 500;

        private static readonly HashSet<string> kinds = ["virus", "bacterium", "archaeon", "eukaryote", "plasmid", "organelle", "other"];
        private static readonly HashSet<string> dataClasses = ["restricted", "public_microbe", "public_eukaryote", "human"];

        /// <param name="kind">virus, bacterium, archaeon, eukaryote, plasmid, organelle or other: what every record of the upload is.</param>
        /// <param name="name">Every record's name; by default its FASTA header description, else its id.</param>
        /// <param name="dataClass">restricted (the default), public_microbe, public_eukaryote or human.</param>
        /// <param name="lengthBp">ZCWP only, required: the sequence's length, which must agree with the window count.</param>
        /// <param name="recordId">ZCWP only: the record's id within the upload, by default "profile".</param>
        /// <param name="predict">
        /// FASTA only. Left out: genes are predicted where a finder is adopted for the kind, and an upload whose finder can't run is stored
        /// without them and says so. true: the same, but refused where they can't be predicted. false: no genes.
        /// </param>
        /// <param name="finder">
        /// The tool to use, by a name <c>GET /api/gene-finders</c> lists (<see cref="GeneFinders"/>); by default chosen by kind, length and the
        /// taxid's family. A virus of unknown family gets Prodigal, so a caller who knows it is a eukaryote's RNA virus asks for orf-rule, which
        /// is better there.
        /// </param>
        public static async Task<Results<Created<UploadResponse>, ProblemHttpResult>> UploadAsync(HttpRequest request, NpgsqlDataSource dataSource,
            ClaimsPrincipal user, ILoggerFactory loggers, GeneFinders finders, string? kind, string? name, string? dataClass, int? taxid,
            long? lengthBp, string? recordId, bool? predict, string? finder, CancellationToken cancellationToken)
        {
            if (kind is null || !kinds.Contains(kind))
                throw new ArgumentException($"kind is required: one of {string.Join(", ", kinds)}.");
            dataClass ??= "restricted";
            if (!dataClasses.Contains(dataClass))
                throw new ArgumentException($"dataClass must be one of {string.Join(", ", dataClasses)}.");
            if (name is { Length: > maxNameLength }) throw new ArgumentException($"name is longer than {maxNameLength} characters.");

            var format = RequestBody.Format(request);
            if (format == BodyFormat.Unsupported) return RequestBody.Unsupported(genBank: true);
            bool asked = predict == true || finder is not null;
            if (asked) CheckPredictable(finders, kind, format, predict, finder);
            bool predicting = format == BodyFormat.Fasta && predict != false && finders.DefaultFor(kind) is not null;
            // What an upload that insists on genes needs to run: the finder it names, else the one its kind falls back on.
            if (asked && (finder is null ? finders.DefaultFor(kind) : finders.Find(finder)) is { IsAvailable: false } missing)
                return TypedResults.Problem($"The gene finder, {missing.Label}, isn't available on this server. Upload without predict to store the sequence alone.",
                    statusCode: StatusCodes.Status503ServiceUnavailable);
            var lineage = predicting && taxid is { } id ? await GeneFinder.LineageAsync(dataSource, id, cancellationToken) : default;
            List<ProfiledRecord> records;
            var genes = new List<GenBankGenes?>();
            var bases = new List<string>();
            byte[] rawSha256;
            long rawByteSize;
            await using (var body = new HashingReadStream(request.Body))
            {
                if (format == BodyFormat.GenBank)
                {
                    var profiled = ProfileGenBank(await ReadAllAsync(body, cancellationToken));
                    records = profiled.Select(p => p.Record).ToList();
                    genes.AddRange(profiled.Select(p => (GenBankGenes?)p.Genes));
                }
                else if (predicting)
                {
                    (records, bases) = ProfileFastaKeepingBases(request.HttpContext, body);
                }
                else
                {
                    records = format == BodyFormat.Fasta
                        ? ProfileFasta(request.HttpContext, body)
                        : [await ReadProfileAsync(body, lengthBp, recordId ?? "profile", cancellationToken)];
                }
                while (genes.Count < records.Count) genes.Add(null);
                rawSha256 = body.Sha256();
                rawByteSize = body.BytesRead;
            }
            var (predicted, problem) = await PredictAsync(finders, bases, kind, finder, lineage, asked, loggers, cancellationToken);
            bases.Clear();

            var rows = records.Select(r => (r, new RecordRow(r.HeaderId, name ?? (r.Description.Length > 0 ? r.Description[..Math.Min(r.Description.Length, maxNameLength)] : r.HeaderId),
                kind, taxid, new Lineage(null, null, null, null, null, null, null, null, null), "{}", DataClass: dataClass))).ToList();
            StoredSource stored;
            await using (var connection = await dataSource.OpenConnectionAsync(cancellationToken))
            await using (var transaction = await connection.BeginTransactionAsync(cancellationToken))
            {
                stored = await RecordStore.StoreAsync(connection, transaction,
                    new SourceRow("user upload", null, null, rawSha256, rawByteSize, null, user.UserId()), rows);
                for (int r = 0; r < records.Count; r++)
                    if (genes[r]?.Layer is { } layer)
                        await RecordGeneLayer.WriteAsync(connection, transaction, stored.SequenceIds[r], layer, GeneNames.Upload);
                    // Its amino-acid k-mers go in under the predicted status, so the curated CVTree index never sees them.
                    else if (predicted.ElementAtOrDefault(r) is { Layer: { } guessed } prediction)
                        await RecordGeneLayer.WritePredictedAsync(connection, transaction, stored.SequenceIds[r], guessed, prediction.Finder, prediction.Version);
                await transaction.CommitAsync(cancellationToken);
            }

            // Hash and lengths only: the sequence never reaches a log (S4.4).
            loggers.CreateLogger(typeof(SequenceUpload).FullName!).LogInformation(
                "User {UserId} uploaded source {SourceId} ({Bytes} bytes, sha256 {Sha256}): {Records} record(s), {Bases} bp, {Genes} genes, " +
                "{Predicted} predicted genes",
                user.UserId(), stored.SourceId, rawByteSize, Convert.ToHexStringLower(rawSha256), records.Count, records.Sum(r => r.LengthBp),
                genes.Sum(g => g?.Layer?.Genes.Genes.Count ?? 0), predicted.Sum(p => p.Layer?.Genes.Genes.Count ?? 0));

            var uploaded = records.Select((r, i) => new UploadedRecordResponse(stored.SequenceIds[i], r.HeaderId, r.LengthBp,
                r.Levels.Count == 0 ? 0 : r.Levels[0].Level.WindowCount, $"/api/sequences/{stored.SequenceIds[i]}",
                genes[i] is { } g ? UploadedGenesResponse.From(g) : null,
                predicted.ElementAtOrDefault(i) is { } p ? new PredictedGenesResponse(p.Finder, p.Layer?.Genes.Genes.Count ?? 0, p.Candidates, FinderVersion: p.Version)
                    : problem is not null ? new PredictedGenesResponse(null, 0, null, problem) : null)).ToList();
            return TypedResults.Created(uploaded[0].Href, new UploadResponse(uploaded));
        }

        // predict is refused rather than ignored, so an upload that asked for genes never comes back silently without them.
        private static void CheckPredictable(GeneFinders finders, string kind, BodyFormat format, bool? predict, string? finder)
        {
            if (predict == false) throw new ArgumentException("finder names the tool that predicts the genes, so it can't go with predict=false.");
            // Only a finder that reads an upload's bases can be named: miniprot-relatives works from other genomes' genes, on the catalogue's genomes.
            if (finder is not null && finders.Find(finder) is not IRecordGeneFinder)
                throw new ArgumentException($"finder is one of {string.Join(", ", finders.All.OfType<IRecordGeneFinder>().Select(f => f.Name))}.");
            if (format != BodyFormat.Fasta)
                throw new ArgumentException(format == BodyFormat.GenBank
                    ? "predict is for FASTA: a GenBank file's CDS features already give the genes, which are an annotation rather than a guess."
                    : "predict is for FASTA: a ZCWP profile carries no bases to read genes from.");
            if (finders.DefaultFor(kind) is null)
                throw new ArgumentException($"No gene finder is adopted for kind {kind}, only for {string.Join(", ", finders.Kinds)}.");
            if (finder is not null && GeneFinders.Refusal(finders.Find(finder)!, kind) is { } refusal) throw new ArgumentException(refusal);
        }

        /// <summary>
        /// POST /api/sequences/{id}/genes (C4b): a gene layer for one of the caller's FASTA uploads, from a GenBank file that holds its
        /// sequence. The file's records are read one at a time; the one whose bases hash to the record's SHA-256 gives the genes, and a
        /// file with none is refused, so an annotation can't be attached to a sequence it wasn't made on. A layer the record had is replaced.
        /// </summary>
        public static async Task<Results<Ok<UploadGenesResponse>, ProblemHttpResult>> AddGenesAsync(HttpRequest request, NpgsqlDataSource dataSource,
            ClaimsPrincipal user, ILoggerFactory loggers, long id, CancellationToken cancellationToken)
        {
            var detail = await Catalogue.DetailAsync(dataSource, id, user.UserId(), cancellationToken);
            if (detail is null || !detail.Owned) return TypedResults.Problem($"No upload {id} of yours.", statusCode: StatusCodes.Status404NotFound);
            if (RequestBody.Format(request) != BodyFormat.GenBank)
                return TypedResults.Problem($"Send the GenBank file as {RequestBody.GenBankContentType}.", statusCode: StatusCodes.Status415UnsupportedMediaType);
            if (detail.SequenceSha256 is null)
                throw new ArgumentException($"Sequence {id} was uploaded as a profile: with no hash of its bases, no file can be shown to match it.");

            var file = await ReadAllAsync(request.Body, cancellationToken);
            (GenBankRecord Record, GenBankGenes Genes)? match = null;
            using (var text = GenBank.Open(file))
                foreach (var record in GenBank.Read(text))
                    if (SHA256.HashData(Encoding.ASCII.GetBytes(record.Sequence)).AsSpan().SequenceEqual(detail.SequenceSha256))
                    {
                        match = (record, GenBank.Genes(record));
                        break;
                    }
            if (match is not { } found)
                throw new ArgumentException($"No record of the file has the bases of sequence {id} (their SHA-256 differs), so its genes aren't this record's.");
            if (found.Genes.Layer is null)
                throw new ArgumentException($"Record {found.Record.Id} of the file has no usable CDS feature ({found.Genes.CodingSequences} in all).");

            await using (var connection = await dataSource.OpenConnectionAsync(cancellationToken))
            await using (var transaction = await connection.BeginTransactionAsync(cancellationToken))
            {
                await RecordGeneLayer.WriteAsync(connection, transaction, id, found.Genes.Layer, GeneNames.Upload);
                await transaction.CommitAsync(cancellationToken);
            }
            loggers.CreateLogger(typeof(SequenceUpload).FullName!).LogInformation("User {UserId} added {Genes} genes to upload {SequenceId}",
                user.UserId(), found.Genes.Layer.Genes.Genes.Count, id);
            return TypedResults.Ok(new UploadGenesResponse(id, found.Record.Id, UploadedGenesResponse.From(found.Genes)));
        }

        private static async Task<byte[]> ReadAllAsync(Stream body, CancellationToken cancellationToken)
        {
            using var bytes = new MemoryStream();
            await body.CopyToAsync(bytes, cancellationToken);
            return bytes.ToArray();
        }

        private static List<ProfiledRecord> ProfileFasta(HttpContext context, Stream body)
        {
            using var text = RequestBody.OpenFasta(context, body);
            return CheckedFasta(RecordStore.Profile(text).ToList());
        }

        /// <summary>The same, keeping each record's bases in memory for the gene finder; nothing is written to disk and no base is stored.</summary>
        private static (List<ProfiledRecord> Records, List<string> Bases) ProfileFastaKeepingBases(HttpContext context, Stream body)
        {
            var (records, bases) = (new List<ProfiledRecord>(), new List<string>());
            using (var text = RequestBody.OpenFasta(context, body))
                foreach (var (headerId, description, sequence) in FastaReader.ReadRecordStreams(text))
                {
                    bases.Add(sequence.ReadToEnd());
                    records.Add(RecordStore.Profile(headerId, description, new StringReader(bases[^1])));
                }
            return (CheckedFasta(records), bases);
        }

        /// <summary>
        /// Every record's predicted layer, or none and the reason when the finder failed on an upload that didn't ask for it: the sequence is
        /// still worth storing, and its answer says it has no genes and why.
        /// </summary>
        private static async Task<(IReadOnlyList<PredictedLayer> Layers, string? Problem)> PredictAsync(GeneFinders finders, List<string> bases, string kind,
            string? finder, (string? Family, string? Order) lineage, bool asked, ILoggerFactory loggers, CancellationToken cancellationToken)
        {
            if (bases.Count == 0) return ([], null);
            // A finder a person names is held to its scope for every record; the rules never choose one outside it.
            if (finder is not null)
                for (int b = 0; b < bases.Count; b++)
                    if (GeneFinders.Refusal(finders.Find(finder)!, kind, bases[b].Length) is { } refusal) throw new ArgumentException($"Record {b + 1}: {refusal}");
            try
            {
                return (await finders.PredictAsync(bases.Select(b => new UnannotatedRecord(b, kind,
                    finder ?? finders.Choose(kind, lineage.Family, b.Length)?.Name ?? throw new InvalidOperationException($"No gene finder reads a {kind} of {b.Length:N0} bases."),
                    lineage.Order)).ToList(), cancellationToken), null);
            }
            catch (GeneFinderException e) when (!asked)
            {
                loggers.CreateLogger(typeof(SequenceUpload).FullName!).LogWarning("An upload is stored without genes: {Reason}", e.Message);
                return ([], "The gene finder could not run, so the sequence is stored without genes.");
            }
        }

        private static List<ProfiledRecord> CheckedFasta(List<ProfiledRecord> records)
        {
            if (records.Count == 0) throw new FormatException("The upload holds no FASTA record (no '>' header line).");
            if (records.FirstOrDefault(r => r.LengthBp == 0) is { } empty) throw new FormatException($"Record {empty.HeaderId} has no bases.");
            if (records.GroupBy(r => r.HeaderId).FirstOrDefault(g => g.Count() > 1) is { } repeated)
                throw new FormatException($"Record id {repeated.Key} appears more than once.");
            return records;
        }

        // Each record's bases are held only while it is profiled and its genes built, then dropped with the record.
        private static List<(ProfiledRecord Record, GenBankGenes Genes)> ProfileGenBank(byte[] file)
        {
            var profiled = new List<(ProfiledRecord, GenBankGenes)>();
            using (var text = GenBank.Open(file))
                foreach (var record in GenBank.Read(text))
                    profiled.Add((RecordStore.Profile(record.Id, record.Description, new StringReader(record.Sequence)), GenBank.Genes(record)));

            if (profiled.Count == 0) throw new FormatException("The upload holds no GenBank record (no LOCUS line).");
            if (profiled.GroupBy(p => p.Item1.HeaderId).FirstOrDefault(g => g.Count() > 1) is { } repeated)
                throw new FormatException($"Record id {repeated.Key} appears more than once.");
            return profiled;
        }

        private static async Task<ProfiledRecord> ReadProfileAsync(Stream body, long? lengthBp, string recordId, CancellationToken cancellationToken)
        {
            if (lengthBp is null) throw new ArgumentException("lengthBp is required with a profile upload.");
            using var bytes = new MemoryStream();
            await body.CopyToAsync(bytes, cancellationToken);
            return RecordStore.FromFineProfile(recordId, ZCurveWindowedProfile.FromBinary(bytes.ToArray()), lengthBp.Value);
        }
    }
}
