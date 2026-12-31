import { loadFinders, queryString, send } from "./api.js";
import { FormLayout, Help, Message, PageHeader, formatBp, html, recordKinds, useEffect, useState } from "./html.js";

const maxBytes = 32 * 1024 * 1024;
// A GenBank file by its name (gzip allowed); anything else is sent as FASTA.
export const isGenBank = name => /\.(gb|gbk|gbff|genbank)(\.gz)?$/i.test(name);
export const genBankType = "application/x-genbank";
export const genBankAccept = ".gb,.gbk,.gbff,.genbank,.gz";

const leftOutLabels = { pseudo: "pseudogenes", partial: "partial", join: "in several parts", location: "unreadable location", table: "other genetic code",
  frame: "not whole codons" };

// What a GenBank record's CDS features gave (UploadedGenesResponse), in one line.
export function genesSummary(g) {
  const out = Object.entries(g.leftOut).filter(([, n]) => n > 0).map(([reason, n]) => `${n.toLocaleString()} ${leftOutLabels[reason] ?? reason}`);
  return `${g.genes.toLocaleString()} genes stored from ${g.kept.toLocaleString()} of ${g.codingSequences.toLocaleString()} CDS (code ${g.geneticCode})` +
    (out.length ? `; left out: ${out.join(", ")}` : "");
}

// What reading the genes from the bases gave (PredictedGenesResponse), in one line; finders are GET /api/gene-finders' answer.
export const predictedSummary = (p, finders = []) => p.problem
  ?? `${p.genes === 0 ? "no genes" : `${p.genes.toLocaleString()} ${p.genes === 1 ? "gene" : "genes"}`} predicted from the bases by ${finders.find(f => f.name === p.finder)?.label ?? p.finder}`;

export function UploadPage() {
  const [file, setFile] = useState(null);
  const [kind, setKind] = useState("virus");
  const [name, setName] = useState("");
  const [taxid, setTaxid] = useState("");
  const [genes, setGenes] = useState("auto");
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState(null);
  const [records, setRecords] = useState(null);
  const [finders, setFinders] = useState([]);
  useEffect(() => { loadFinders().then(setFinders).catch(() => {}); }, []);

  // Prediction is offered only where the API does it: FASTA, of a kind some finder reads. A finder that names its organisms in its choice
  // (the ORF rule: RNA viruses of eukaryotes) can also be picked by hand, where this server can run it. One that works from other genomes'
  // genes (miniprot-relatives, run on the catalogue's genomes) reads no upload, so it isn't offered.
  const forKind = finders.filter(f => f.fromBases && f.kinds.includes(kind));
  const byHand = forKind.filter(f => f.choice && f.available);
  const canPredict = forKind.length > 0 && (!file || !isGenBank(file.name));
  const choice = genes === "auto" || genes === "none" || byHand.some(f => f.name === genes) ? genes : "auto";

  async function submit(event) {
    event.preventDefault();
    setError(null);
    setRecords(null);
    if (file.size > maxBytes) { setError("An upload is limited to 32 MiB; a GenBank file may be sent gzip-compressed (.gbff.gz)."); return; }
    setBusy(true);
    try {
      // The file itself is the body: the API profiles it and keeps no DNA.
      const contentType = isGenBank(file.name) ? genBankType : "text/x-fasta";
      const asked = !canPredict || choice === "auto" ? { kind, name, taxid }
        : choice === "none" ? { kind, name, taxid, predict: "false" } : { kind, name, taxid, finder: choice };
      const result = await send(`/api/sequences${queryString(asked)}`, { method: "POST", body: file, contentType });
      setRecords(result.records);
    } catch (e) {
      setError(e.message);
    } finally {
      setBusy(false);
    }
  }

  const form = html`<form class="stack" onSubmit=${submit}>
      <label class="field"><span>FASTA or GenBank file (up to 32 MiB)<${Help}>FASTA gives the sequences only. GenBank (.gb, .gbk, .gbff, as
          NCBI, Prokka, Bakta or PGAP write them; gzip is fine) also gives each record's genes from its CDS features.<//></span>
        <input type="file" accept=${`.fa,.fasta,.fna,.txt,${genBankAccept}`} required onChange=${e => setFile(e.target.files[0] ?? null)} />
      </label>
      <label class="field"><span>Kind<${Help}>What the sequences are. It decides which searches, maps and comparisons they join.<//></span>
        <select value=${kind} onChange=${e => setKind(e.target.value)}>
          ${recordKinds.map(([value, label]) => html`<option key=${value} value=${value}>${label}</option>`)}
        </select>
      </label>
      <label class="field"><span>Name (optional)</span><input value=${name} onInput=${e => setName(e.target.value)} /></label>
      <label class="field"><span>NCBI taxid (optional)<${Help}>The NCBI Taxonomy id of the organism, if you know it: the record page then
          shows NCBI's lineage for it, and a virus's family chooses how its genes are read.<//></span><input type="number" min="1" value=${taxid} onInput=${e => setTaxid(e.target.value)} /></label>
      ${canPredict && html`<label class="field"><span>Genes<${Help}>A FASTA file carries no gene annotation, so genes are read from the bases:
          by ${forKind.map(f => f.label).join(" or ")}. "Automatic" chooses by the kind and, for a virus, by the family of its taxid. Without a
          taxid, choose by hand the one whose name fits your organism, if one does; for any other it is the wrong choice.<//></span>
        <select value=${choice} onChange=${e => setGenes(e.target.value)}>
          <option value="auto">Predict them (automatic)</option>
          ${byHand.map(f => html`<option key=${f.name} value=${f.name}>${f.choice}</option>`)}
          <option value="none">Leave them out</option>
        </select></label>`}
      <button class="primary" type="submit" disabled=${busy || !file}>${busy ? "Uploading…" : "Upload"}</button>
    </form>
    ${error && html`<${Message} error>${error}<//>`}
    ${records && html`<section class="panel"><h2>Stored ${records.length} ${records.length === 1 ? "record" : "records"}</h2>
      <ul class="plain">${records.map(r => html`<li key=${r.id}>
        <a href="#/sequences/${r.id}">${r.recordId}</a> · ${formatBp(r.lengthBp)} · ${r.windowCount.toLocaleString()} windows
        ${r.genes && html`<div class="hint">${genesSummary(r.genes)}</div>`}
        ${r.predicted && html`<div class="hint">${predictedSummary(r.predicted, finders)}</div>`}
      </li>`)}</ul>
    </section>`}`;

  const guide = html`<section class="panel"><h2>What happens</h2>
      <p>Each record of the file becomes one record of yours, profiled as it is read. They're private: only you see them in the catalogue,
        and only your searches can find them.</p></section>
    <section class="panel"><h2>What is kept</h2>
      <p>Each record's Z-curve profile, its dinucleotide and 6-mer counts, its hashes and the details you give here; from a GenBank file
        also each gene's Z-curve windows, its name and the amino-acid 4-mer counts of its proteins; from predicted genes the windows and the
        4-mer counts. The DNA itself is held in memory only while it is read, and no protein is kept.</p></section>
    <section class="panel"><h2>What you get</h2><ul>
      <li>Find-similar and localize search your records along with the catalogue, and Compare draws them beside any other record.</li>
      <li>For a virus: a guess at its bacterial or archaeal host genus from its 6-mers, on its record page. On phages with a known host the right
        genus comes first about one time in five, and is among the five guesses one time in three.</li>
      <li>From FASTA of a virus, bacterium, archaeon or plasmid: genes predicted from the bases, marked "Predicted" wherever they are listed.
        They join the gene list, your protein searches and gene pairs, and give relatives by protein content, marked "Suggested". They carry
        no name and no family. A bacterial genome takes about half a minute. A GenBank file of the same sequence can replace them
        with its annotation later, from the record's page.</li>
      <li>From GenBank, the genes too: the gene list with names and membrane-like marks, your protein searches over them, gene pairs with any
        catalogue genome on Compare, and relatives by protein content, which find the genus more often than the dinucleotide signature.
        CDS in several parts, partial or pseudo are left out, as for catalogue genomes.</li></ul></section>
    <section class="panel"><h2>Limits</h2><ul>
      <li>One file of up to 32 MiB: a bacterial genome, a set of viruses, or a few chromosomes of a small eukaryote. A large genome as GenBank
        fits gzip-compressed.</li>
      <li>Every record of the file gets the kind chosen here. The records of a bacterial or archaeal file are read as one genome when its genes
        are predicted, so upload one genome per file.</li></ul></section>`;

  return html`<${PageHeader} title="Upload" lede="Add your own sequences: a FASTA or GenBank file becomes private records you can search, compare and open like any other." />
    <${FormLayout} form=${form} guide=${guide} />`;
}
