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
    /// FASTA streams in one pass through <see cref="FastaReader.ReadRecordStreams"/> and <see cref="RecordStore.Profile(TextReader)"/>:
    /// every record is profiled as it arrives and never exists as a string, and the body is hashed on the way
    /// (<see cref="HashingReadStream"/>). Only the profile, the hashes and the metadata are stored, as for a download.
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
        public static async Task<Results<Created<UploadResponse>, ProblemHttpResult>> UploadAsync(HttpRequest request, NpgsqlDataSource dataSource,
            ClaimsPrincipal user, ILoggerFactory loggers, string? kind, string? name, string? dataClass, int? taxid, long? lengthBp, string? recordId,
            CancellationToken cancellationToken)
        {
            if (kind is null || !kinds.Contains(kind))
                throw new ArgumentException($"kind is required: one of {string.Join(", ", kinds)}.");
            dataClass ??= "restricted";
            if (!dataClasses.Contains(dataClass))
                throw new ArgumentException($"dataClass must be one of {string.Join(", ", dataClasses)}.");
            if (name is { Length: > maxNameLength }) throw new ArgumentException($"name is longer than {maxNameLength} characters.");

            var format = RequestBody.Format(request);
            if (format == BodyFormat.Unsupported) return RequestBody.Unsupported(genBank: true);
            List<ProfiledRecord> records;
            var genes = new List<GenBankGenes?>();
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
                else
                {
                    records = format == BodyFormat.Fasta
                        ? ProfileFasta(request.HttpContext, body)
                        : [await ReadProfileAsync(body, lengthBp, recordId ?? "profile", cancellationToken)];
                    genes.AddRange(records.Select(_ => (GenBankGenes?)null));
                }
                rawSha256 = body.Sha256();
                rawByteSize = body.BytesRead;
            }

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
                await transaction.CommitAsync(cancellationToken);
            }

            // Hash and lengths only: the sequence never reaches a log (S4.4).
            loggers.CreateLogger(typeof(SequenceUpload).FullName!).LogInformation(
                "User {UserId} uploaded source {SourceId} ({Bytes} bytes, sha256 {Sha256}): {Records} record(s), {Bases} bp, {Genes} genes",
                user.UserId(), stored.SourceId, rawByteSize, Convert.ToHexStringLower(rawSha256), records.Count, records.Sum(r => r.LengthBp),
                genes.Sum(g => g?.Layer?.Genes.Genes.Count ?? 0));

            var uploaded = records.Select((r, i) => new UploadedRecordResponse(stored.SequenceIds[i], r.HeaderId, r.LengthBp,
                r.Levels.Count == 0 ? 0 : r.Levels[0].Level.WindowCount, $"/api/sequences/{stored.SequenceIds[i]}",
                genes[i] is { } g ? UploadedGenesResponse.From(g) : null)).ToList();
            return TypedResults.Created(uploaded[0].Href, new UploadResponse(uploaded));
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
            var records = RecordStore.Profile(text).ToList();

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
