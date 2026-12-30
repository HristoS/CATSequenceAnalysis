import { get, loadGenes } from "./api.js";
import { FilterBox, HowTo, Message, Pager, PanelBar, Segmented, formatBp, helpText, html, useEffect, useMemo, usePaged, useRef, useState } from "./html.js";
import { drawCurves, useZoom, views } from "./zcurve3d.js";

// A gene layer read from the bases where no provider annotates any (GeneFinder, migrations 0031 and 0034): nameSource says so, and a predicted
// layer is marked everywhere it is listed, because it is a guess and an annotated layer is not.
export const isPredicted = list => list?.nameSource === "predicted";

// What goes in a gene's name slot. A predicted gene has neither name nor family, so the slot says what it is instead of a dash: the
// author's call, 2026-12-22 ("for name just display Predicted").
export const geneLabel = (gene, predicted = false, fallback = "–") =>
  gene.name ?? gene.product ?? gene.familyId ?? (predicted ? "Predicted" : fallback);

export const PredictedBadge = () => html`<p class="badges"><span class="methodbadge predicted" title=${PREDICTED_TITLE}>Predicted</span>
  <span class="hint">Read from the bases, not annotated by a provider.</span></p>`;

const PREDICTED_TITLE = "No provider annotates genes on this record, so they were read from its bases by a gene finder.";

// What each finder got on annotated genomes (results/README.md §2, 2026-12-30), so a reader can judge the list.
export const PredictedHowTo = ({ finder }) => html`<${HowTo} title="How these genes were found">
  ${finder === "prodigal"
    ? html`<p>No provider annotates genes on this record, so Prodigal 2.6.3 read them from the bases alone. It is the usual gene finder for
        bacteria, archaea and phages.</p>
      <p>On 100 annotated phages it found 96.4% of the genes, 96.0% of its calls were annotated genes, and 87.3% of the genes got the
        annotated start. On 100 other viruses it found 93.4%, but only 63.1% with the annotated start. So expect a few genes to be missing, a
        few to be spurious, and some to start earlier or later than a curator would put them, most of all in viruses of eukaryotes.</p>`
    : html`<p>No provider annotates genes on this record, so they were read from the bases alone: every ORF of 50 aa and up, from its first in-frame
        ATG to its stop, kept longest first. One buried in a longer gene is kept only when it starts near that gene's start.</p>
      <p>On 466 annotated genomes of eukaryote-infecting RNA viruses the rule found 98.1% of the genes, with 0.33 extra calls for
        every real gene, and gave 92.2% of them the annotated start. So expect a few genes to be spurious, and some to start earlier or later
        than a curator would put them.</p>`}
  <p>A predicted gene carries no name and no protein family. It joins protein search and gene pairing, but it is left out of the
    protein null's statistics. Relatives found through predicted proteins are marked "Suggested", and are always annotated genomes.</p><//>`;

const rowsPerPage = 25;
const samplesPerWindow = 24;
// Gene curves by codon position: green for position 1, purple for position 2 (blue and orange are the heat strip's signs).
const positionColours = ["--p3", "--p4"];
// Merged or apart, remembered for the session and shared by the record page's gene view and the compare page's picked genes.
let lastPositions = "merged";
export const rememberedPositions = () => lastPositions;
export const rememberPositions = v => { lastPositions = v; };
// The heat strip's rows, each with its meaning for hover. The 9 (windows): each axis's mean, trend and curvature over codon positions 1
// and 2 merged. The stored 27 (codonWindows, ZCurveCodonProfile): those 9 for position 1 alone, for position 2 alone, then the mean over
// the window's codons of position 1's axis times position 2's, in three headed blocks.
const axisMeaning = { x: "purine − pyrimidine", y: "amino − keto", z: "strong − weak, GC" };
const momentMeaning = { mean: "mean over the window", trend: "trend: how it changes along the window", curvature: "curvature: how that change bends" };
const momentRows = ["mean", "trend", "curvature"].flatMap(moment => ["x", "y", "z"].map(axis => ({ axis, moment, label: `${axis} ${moment}` })));
const features = momentRows.map(r => ({ block: null, label: r.label,
  meaning: `${r.axis} (${axisMeaning[r.axis]}) over codon positions 1 and 2, ${momentMeaning[r.moment]}` }));
const codonBlocks = ["Codon position 1 (first base)", "Codon position 2 (second base)",
  "Position 1 × position 2 (together they nearly fix the amino acid)"];
const codonFeatures = [1, 2].flatMap(p => momentRows.map(r => ({ block: p - 1, label: r.label,
  meaning: `${r.axis} (${axisMeaning[r.axis]}) at codon position ${p}, ${momentMeaning[r.moment]}` })))
  .concat(["x", "y", "z"].flatMap(a => ["x", "y", "z"].map(b => ({ block: 2, label: `${a}₁ × ${b}₂`,
    meaning: `${a} at codon position 1 (${axisMeaning[a]}) times ${b} at position 2 (${axisMeaning[b]}), mean over the window's codons: ` +
      "high when the two go together in a codon" }))));

export { loadGenes };

// A gene's GC over codon positions 1 and 2, from its stored windows: each window's z mean (its third number) is (S − W) per position on
// −1…1, so its GC is (1 + z) / 2; a gene's windows are all one size, so they're averaged equally. This is what sends a gene's curve one
// way or another with the drift kept.
export const gc12 = windows => windows.reduce((sum, m) => sum + (1 + m[2]) / 2, 0) / Math.max(1, windows.length);
export const formatGc12 = windows => `GC₁₂ ${(gc12(windows) * 100).toFixed(1)} %`;

function useGenes(id) {
  const [state, setState] = useState({ list: null, error: null });
  useEffect(() => {
    let live = true;
    setState({ list: null, error: null });
    loadGenes(id).then(list => { if (live) setState({ list, error: null }); }).catch(e => { if (live) setState({ list: null, error: e.message }); });
    return () => { live = false; };
  }, [id]);
  return state;
}

// The record's mean gene window as signature bars: the third view of the signature panel.
export function GeneLayerSignature({ id }) {
  const { list, error } = useGenes(id);
  if (error) return html`<${Message}>${error}<//>`;
  if (!list) return html`<${Message}>Loading the gene layer…<//>`;
  if (list.geneCount === 0) return html`<${Message}>No genes are stored for this record: the gene layer covers BV-BRC genomes and NCBI-annotated eukaryotes.<//>`;
  const peak = Math.max(...list.meanWindow.map(v => Math.abs(v.value)), 1e-9);
  return html`${isPredicted(list) && html`<${PredictedBadge} />`}
    <div class="bars">${list.meanWindow.map(v => html`<div class="bar" key=${v.name} title=${v.meaning}>
      <span class="mono">${v.name}</span>
      <div class="track"><i class=${v.value < 0 ? "negative" : "positive"} style=${{ width: `${(Math.abs(v.value) / peak) * 50}%` }}></i></div>
      <span class="mono num">${v.value.toFixed(3)}</span>
    </div>`)}</div>
    <p class="hint">A summary, not the stored profile: the mean window of this record's ${list.geneCount.toLocaleString()} genes
      (${list.windowCount.toLocaleString()} windows), with codon positions 1 and 2 merged. Means are coding composition; trend and curvature
      say how it changes along a window. The stored profile, 27 numbers per window, is the strip under a gene's curve: pick a gene in the
      Genes list below.</p>`;
}

// The record's gene list, the list side of its genes workspace (docs/ui-layout.md G5). The page holds the pick: selected is the picked
// gene's index (null when none), onSelect(gene) changes it, and the page draws that gene's GeneView and highlights it on the path.
export function GenesPanel({ id, selected = null, onSelect = () => {} }) {
  const { list, error } = useGenes(id);
  const sequences = list?.sequences ?? [];
  const genes = useMemo(() => list?.genes ?? [], [list]);
  // One rule per kind, each the best its check found (results/README.md §2), all read at codon position 2 since 2026-12-04: bacteria
  // and archaea the mean −(x₂ + y₂), viruses the most water-repelling window, eukaryotes a model on the whole 27-number profile. Kinds
  // without a checked rule get no cut.
  const cut = list?.membraneLikeCut ?? null;
  const rule = list?.membraneRule ?? "mean";
  const marked = g => cut != null && g.membraneScore != null && g.membraneScore >= cut;
  const scoreTitle = g => rule === "model" ? `membrane score ${g.membraneScore.toFixed(2)}, membrane-like from ${cut}`
    : rule === "peak" ? `most water-repelling window −(x₂ + y₂) ${g.membraneScore.toFixed(3)}, cut ${cut.toFixed(3)}`
    : `−(x₂ + y₂) ${g.membraneScore.toFixed(3)}, cut ${cut.toFixed(3)}`;
  // Every gene's mean hydropathy, read like Kyte–Doolittle's sign (positive: water-repelling), on hover of its Profile cell.
  const hydropathyTitle = g => g.hydropathy == null ? "" : `hydropathy, mean −(x₂ + y₂) over its windows: ${g.hydropathy.toFixed(3)}`;
  const paged = usePaged(genes, { size: rowsPerPage,
    text: g => `${g.name ?? ""} ${g.product ?? ""} ${g.familyId ?? ""} ${sequences[g.sequence] ?? ""} ${marked(g) ? "membrane-like" : ""}` });
  useEffect(() => { paged.setNeedle(""); }, [id]);
  // The page draws the picked gene and captions it, so it is told whether this layer is predicted along with the gene.
  const pick = g => onSelect({ ...g, predicted: isPredicted(list) });
  const clear = () => onSelect(null);
  const onPage = selected != null && paged.rows.some(g => g.index === selected);

  if (error) return html`<${Message}>${error}<//>`;
  if (!list) return html`<${Message}>Loading the genes…<//>`;
  if (list.geneCount === 0) return html`<${Message}>No genes are stored for this record: the gene layer covers BV-BRC genomes and NCBI-annotated eukaryotes, genes of 50 aa and up.<//>`;

  // Nothing to filter on in a layer whose genes have no name, product or family, which is every predicted one: the box would match nothing.
  const filterable = sequences.length > 0 || genes.some(g => g.name || g.product || g.familyId);
  return html`${isPredicted(list) && html`<${PredictedBadge} />`}
    ${filterable && html`<${FilterBox} paged=${paged} label=${sequences.length ? "Product or sequence contains" : "Product or family contains"}
      placeholder=${sequences.length ? "e.g. NC_ or kinase" : cut != null ? "e.g. gyrase or membrane-like" : "e.g. gyrase"} />`}
    <div class="tablewrap"><table class="genetable">
      <thead><tr><th class="num">#</th><th class="num" title=${sequences.length > 0 ? "Position, and under it the sequence the gene lies on" : null}>Position</th><th class="strand" title="Strand: + forward, − reverse" aria-label="Strand">±</th><th class="num">aa</th><th>Product</th>${cut != null && html`<th>Profile</th>`}</tr></thead>
      <tbody>${paged.rows.map(g => html`<tr key=${g.index}
          class=${selected === g.index ? "row picked" : "row"} tabIndex="0" onClick=${() => pick(g)}
          onKeyDown=${e => { if (e.key === "Enter") pick(g); }}>
        <td class="num">${g.index + 1}</td>
        <td class="num">${formatBp(g.startBp)}${sequences.length > 0 && html`<span class="seqname mono">${sequences[g.sequence] ?? "–"}</span>`}</td>
        <td class="strand">${g.strand === "Reverse" ? "−" : "+"}</td>
        <td class="num">${g.residues.toLocaleString()}</td>
        <td class="product" title=${g.familyId ?? ""}>${geneLabel(g, isPredicted(list))}</td>
        ${cut != null && html`<td title=${hydropathyTitle(g)}>${marked(g) && html`<span class="genemark" title=${`${scoreTitle(g)}; ${hydropathyTitle(g)}`}>membrane-like</span>`}</td>`}
      </tr>`)}</tbody>
    </table></div>
    ${paged.filtered.length === 0 && html`<${Message}>No gene matches.<//>`}
    <${Pager} paged=${paged} noun="genes" />
    ${cut != null && html`<p class="hint">${membraneHint(rule, cut)} A hint from the profile, not an annotation. Hover a gene's Profile
      cell for its hydropathy.</p>`}
    ${isPredicted(list) && html`<${PredictedHowTo} finder=${list.finder} />`}
    ${selected != null && !onPage && html`<p class="showing">Drawn: gene #${selected + 1}, which isn't on this page.
      <button type="button" onClick=${() => paged.locate(g => g.index === selected)}>Show it in the table</button>
      <button type="button" class="quiet" onClick=${clear}>Clear</button></p>`}`;
}

// What the membrane-like mark means for this kind of organism, with what its check measured (results/README.md §2, 2026-12-04: codon
// position 2, which fixes most of an amino acid's hydropathy; the rules before merged positions 1 and 2).
function membraneHint(rule, cut) {
  if (rule === "peak") return html`Membrane-like: the gene's most water-repelling stretch, read from the second bases of its codons
    (−(x₂ + y₂) of its most water-repelling window ≥ ${cut.toFixed(3)}), looks like a membrane protein's. Over 9,600 virus genomes the mark
    catches 87% of genes named as membrane proteins, mostly holins, and 6% of soluble ones, so about two in three marked named genes are
    membrane proteins.`;
  if (rule === "model") return html`Membrane-like: the gene's whole stored profile (codon positions 1 and 2 and how they pair, its most
    water-repelling stretch and its length, weighed together) reads like a membrane protein's. On eukaryote genomes it wasn't fitted on,
    the mark caught about 89% of genes named as membrane proteins (transporters, permeases) and 7% of soluble ones, so about two in three
    marked named genes are membrane proteins. Checked on fungi, plants and animals.`;
  return html`Membrane-like: the second bases of the gene's codons read as water-repelling (−(x₂ + y₂) ≥ ${cut.toFixed(3)}), as membrane
    proteins' stretches are. Over 1,000 bacteria the mark catches 91% of genes named as membrane proteins and 5% of soluble ones, so about
    three in four marked named genes are membrane proteins; in GC-rich genomes it marks more soluble genes (8.5%). Checked on bacteria
    and archaea.`;
}

// A gene's neighbours: its best match in each of the record's nearest genomes. For a gene its provider never named — a predicted one above
// all — this is what can still be said about it. Asked for on request, because the server reads each neighbouring record's gene layer.
export function GeneNeighbours({ id, index, predicted = false }) {
  const [result, setResult] = useState(null);
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState(null);
  useEffect(() => { setResult(null); setError(null); }, [id, index]);

  async function find() {
    setBusy(true);
    setError(null);
    try { setResult(await get(`/api/sequences/${id}/genes/${index}/neighbours`)); }
    catch (e) { setError(e.message); }
    finally { setBusy(false); }
  }

  return html`<section class="panel"><${PanelBar} title="Similar genes elsewhere" help=${NEIGHBOURS_HELP} />
    ${!result && html`<p>${predicted
      ? html`This gene was read from the bases, so nothing names it. Its best match in each of this record's nearest genomes is the closest
        thing to an identification the platform can give.`
      : html`The best match of gene #${index + 1} in each of this record's nearest genomes, by the same score as protein search.`}</p>
      <p class="actions"><button type="button" onClick=${find} disabled=${busy}>${busy ? "Searching…" : "Find similar genes"}</button></p>`}
    ${error && html`<${Message} error>${error}<//>`}
    ${result && (result.neighbours.length === 0
      ? html`<${Message}>No comparable gene in the ${result.genomes.toLocaleString()} nearest genomes with a gene layer: none is within
          ±10% of this gene's length${result.gene.residues >= 500 ? " of 500 aa or more" : ""}.<//>`
      : html`<ol class="relatives">${result.neighbours.map(n => html`<li key=${n.sequence.id}>
            <span>${n.gene.name ?? n.gene.product ?? (n.nameSource === "predicted" ? "another predicted gene" : "unnamed")}
              ${n.reciprocal && html`<span class="ok" title="This gene is its best match back, which is how orthologs are usually paired">✓ reciprocal</span>`}
              <span class="hint"><a href="#/sequences/${n.sequence.id}">${n.sequence.name || n.sequence.recordId}</a>${
                n.gene.familyId ? html` · ${n.gene.familyId}` : ""}</span></span>
            <span class="mono">${n.score.toFixed(3)}</span>
          </li>`)}</ol>
        <p class="hint">Best first; the number is the gene score, 1 is identical. Searched the ${result.genomes.toLocaleString()} nearest
          genomes that have a gene layer, ranked by ${result.signature}. <b>These names belong to the neighbours</b>, not to this gene:
          a good match makes a shared function likely, it does not assign one.</p>`)}
  </section>`;
}

const NEIGHBOURS_HELP = "The best-matching gene in each of this record's nearest genomes, scored on the stored gene windows exactly as " +
  "protein search scores them. A reciprocal best hit — where the match's own best match back is this gene — is how orthologs are usually " +
  "paired; between same-genus eukaryotes 93–99.8% of such pairs carry the same protein name. Nothing is stored, and no name or family is " +
  "copied onto this gene. If this record has no amino-acid k-mers, its nearest genomes come from the dinucleotide signature, which is weak " +
  "for small viruses, so a homolog may simply not be among them.";

// The running sums inside a window at t in [-1, 1] (on the window of W positions), from scaled Legendre moments m0, m1, m2 of one axis
// averaged over `count` bases: count / 2 * (m0 (t + 1) + sqrt(3) m1 (t^2 - 1) / 2 + sqrt(5) m2 (t^3 - t) / 2). Exact at the window's ends.
// The merged curve (windows, count W) is the sum of position 1's and position 2's (codonWindows, counts first and second), because the
// classic 9 are those two weighted by their counts (ZCurveCodonProfile.MixedMoments).
function walk(windows, positions, offset, countOf) {
  const points = [[0, 0, 0]], at = [0], marks = [];
  windows.forEach((m, w) => {
    const start = points[points.length - 1], from = at[at.length - 1], count = countOf(w);
    for (let s = 1; s <= samplesPerWindow; s++) {
      const t = -1 + 2 * s / samplesPerWindow;
      points.push(start.map((v, a) => v + count / 2 * (m[offset + a] * (t + 1) + Math.sqrt(3) * m[offset + 3 + a] * (t * t - 1) / 2 +
        Math.sqrt(5) * m[offset + 6 + a] * (t * t * t - t) / 2)));
      at.push(from + positions * s / samplesPerWindow);
    }
    marks.push(points.length - 1);
  });
  // Each axis's least-squares line against position: the gene's overall coding composition, which "drift removed" subtracts.
  const n = at.length, meanAt = at.reduce((a, b) => a + b, 0) / n, spread = at.reduce((a, p) => a + (p - meanAt) ** 2, 0) || 1;
  const fits = [0, 1, 2].map(a => {
    const mean = points.reduce((s, p) => s + p[a], 0) / n;
    const slope = points.reduce((s, p, i) => s + (at[i] - meanAt) * (p[a] - mean), 0) / spread;
    return [mean - slope * meanAt, slope];
  });
  return { points, at, marks, fits };
}

// The gene's curve over codon positions 1 and 2 merged, from the classic 9 per window.
export const genePath = (windows, positions) => walk(windows, positions, 0, () => positions);

// The same curve split in two: codon position 1's bases alone and position 2's alone, from the stored 27 per window. Window w of W merged
// positions holds `first` position-1 bases (the even merged positions), as MixedMoments counts them; the two curves add up to genePath's.
export function positionPaths(codonWindows, positions) {
  const first = w => Math.floor(((w + 1) * positions + 1) / 2) - Math.floor((w * positions + 1) / 2);
  return [walk(codonWindows, positions, 0, first), walk(codonWindows, positions, 9, w => positions - first(w))];
}

// One plot of the record's PlotPair: the page owns View and Drift (viewSet, drift from usePlotSettings), so this draws no toolbar.
export function GeneView({ id, index, viewSet, drift }) {
  const [gene, setGene] = useState(null);
  const [error, setError] = useState(null);
  // Removing the drift leaves a shape about as large as the rebuilt curve's error (gene_curve_check.cs), so the help on the shared Drift
  // switch says to read a drift-removed gene as a sketch.
  const [view, setView] = useState(viewSet?.view ?? "3d");
  useEffect(() => { if (viewSet) setView(viewSet.view); }, [viewSet]);
  const canvas = useRef(null), tip = useRef(null), screens = useRef([]), angles = useRef(views["3d"]), drag = useRef(null);
  // Merged (one curve) or apart (codon position 1's and position 2's curves, which add up to it); kept from one gene to the next.
  const [positions, setPositions] = useState(lastPositions);
  const choosePositions = v => { rememberPositions(v); setPositions(v); };

  useEffect(() => {
    let live = true;
    setGene(null); setError(null);
    get(`/api/sequences/${id}/genes/${index}`).then(g => { if (live) setGene(g); }).catch(e => { if (live) setError(e.message); });
    return () => { live = false; };
  }, [id, index]);
  const apart = positions === "apart" && !!gene?.codonWindows;
  const shapes = useMemo(() => (!gene ? null : apart ? positionPaths(gene.codonWindows, gene.windowPositions)
    : [genePath(gene.windows, gene.windowPositions)]), [gene, apart]);

  const redraw = () => {
    if (!shapes || !canvas.current) return;
    const curves = shapes.map((shape, c) => ({
      points: drift === "kept" ? shape.points : shape.points.map((p, i) => p.map((v, a) => v - (shape.fits[a][0] + shape.fits[a][1] * shape.at[i]))),
      from: apart ? positionColours[c] : "--seq-a", to: apart ? positionColours[c] : "--seq-b", marks: shape.marks,
    }));
    screens.current = drawCurves(canvas.current, curves, { yaw: angles.current[0], pitch: angles.current[1], zoom: zoomer.zoom.current }).screens;
  };
  const zoomer = useZoom(canvas, redraw, [shapes, drift]);
  useEffect(() => { if (view !== "free") angles.current = views[view]; redraw(); }, [shapes, drift, view]);
  useEffect(() => {
    if (!canvas.current) return;
    const observer = new ResizeObserver(redraw);
    observer.observe(canvas.current);
    return () => observer.disconnect();
  });

  const down = e => {
    tip.current.hidden = true;
    if (zoomer.down(e)) return;
    drag.current = { x: e.clientX, y: e.clientY, angles: angles.current }; e.currentTarget.setPointerCapture(e.pointerId);
  };
  const up = () => { drag.current = null; zoomer.up(); };
  const move = e => {
    if (zoomer.move(e)) return;
    if (drag.current) {
      const d = drag.current;
      angles.current = [d.angles[0] + (e.clientX - d.x) * 0.01, Math.max(-1.55, Math.min(1.55, d.angles[1] + (e.clientY - d.y) * 0.01))];
      if (view !== "free") setView("free"); else redraw();
      return;
    }
    const r = canvas.current.getBoundingClientRect(), mx = e.clientX - r.left, my = e.clientY - r.top;
    let best = -1, curve = 0, bestDistance = 14 * 14;
    screens.current.forEach((screen, c) => screen.forEach((p, k) => {
      const d = (p[0] - mx) ** 2 + (p[1] - my) ** 2;
      if (d < bestDistance) { bestDistance = d; best = k; curve = c; }
    }));
    if (best < 0) { tip.current.hidden = true; return; }
    const point = screens.current[curve][best];
    tip.current.textContent = (apart ? `codon position ${curve + 1} · ` : "") +
      `about amino acid ${Math.round(shapes[curve].at[best] / 2).toLocaleString()} · window ${Math.max(1, Math.ceil(best / samplesPerWindow))}`;
    tip.current.hidden = false;
    tip.current.style.left = `${Math.min(point[0] + 12, r.width - tip.current.offsetWidth - 6)}px`;
    tip.current.style.top = `${Math.max(6, point[1] - 14)}px`;
  };

  if (error) return html`<div class="zpath empty">${error}</div>`;
  if (!gene) return html`<div class="zpath empty">Loading the gene's windows…</div>`;
  const g = gene.gene;
  const strip = gene.codonWindows ?? gene.windows;
  const peak = Math.max(...strip.flat().map(Math.abs), 1e-9);
  return html`<div class="zpath">
      <canvas ref=${canvas} role="img" aria-label=${`Z-curve of gene ${index + 1} over codon positions 1 and 2; drag to rotate`}
        onPointerDown=${down} onPointerMove=${move} onPointerUp=${up} onPointerCancel=${up}
        onPointerLeave=${() => { if (!drag.current) tip.current.hidden = true; }}></canvas>
      <div class="ztip" ref=${tip} hidden></div>
    </div>
    ${gene.codonWindows && html`<div class="genepositions">
      <${Segmented} label="Codon positions" value=${positions} onChange=${choosePositions} help=${helpText.genePositions}
        options=${[["merged", "Merged"], ["apart", "Apart"]]} />
      ${apart && html`<p class="legend">${positionColours.map((colour, c) => html`<span key=${colour}>
        <span class="dot" style=${{ "--swatch": `var(${colour})` }}></span>codon position ${c + 1}</span>`)}</p>`}
    </div>`}
    <p class="hint">${`${formatBp(g.startBp)}–${formatBp(g.endBp)} on the ${g.strand === "Reverse" ? "reverse" : "forward"} strand · ` +
      `${g.residues.toLocaleString()} aa · ${formatGc12(gene.windows)} · ${g.windows} windows; rings mark window ends`}</p>
    <p class="hint">${gene.codonWindows
      ? `Stored gene profile: 27 numbers per window, a column per window. The curve above is drawn from codon positions 1 and 2 ${apart
        ? "apart (the strip's first two blocks)" : "merged"}; the pair block isn't part of it.`
      : "9 numbers per window over codon positions 1 and 2 merged, a column per window."} Hover a row for its meaning.</p>
    <${HeatStrip} windows=${strip} peak=${peak} />
    <${HowTo}><p>The gene's Z-curve over codon positions 1 and 2, redrawn from its stored windows alone (no bases): each window's mean,
      trend and curvature give a smooth piece that ends exactly where the true curve does. Between window ends it's an approximation: on
      E. coli genes the worst gap is about 11–13% of the whole path, but about 40% of what's left once the drift (the gene's overall coding
      composition) is removed, so read the drift-removed bends as a sketch.</p>
      <p>x is purine − pyrimidine, y amino − keto, z strong − weak (GC). Mean is the window's average, trend how it changes along the
      window, curvature how that change bends.${gene.codonWindows
        ? " The curve merges the first two blocks of the strip, weighting each position by its share of the window."
        : ""} Blue is positive, orange negative, darker further from zero.</p>
      ${gene.codonWindows && html`<p>Codon positions apart draws two curves: the walk over the first bases of the codons alone, and over
        the second bases alone. Added together they give the merged curve exactly, so each shows its share of it. The second base decides
        most of an amino acid's character: x + y at position 2 follows how water-repelling the amino acid is, so a membrane-spanning
        stretch (a run of water-repelling amino acids) can show as a turn of position 2's curve, not checked on data yet. The pair block (position 1 × position 2) says which bases
        sit together in a codon. It holds nothing about where along the window they sit, so it can't shape either curve.</p>`}<//>`;
}

// One gene's windows as a heat strip: a row per number (the stored 27 in three headed blocks, or the merged 9 of a classic job), a column
// per window; peak sets full colour, so strips shown side by side share one. Hovering a label or a cell gives the row's meaning.
export function HeatStrip({ windows, peak }) {
  const rows = windows[0]?.length === codonFeatures.length ? codonFeatures : features;
  return html`<div class="heat" style=${{ gridTemplateColumns: `${rows === codonFeatures ? 96 : 110}px repeat(${windows.length}, minmax(18px, 1fr))` }}>
    <span></span>${windows.map((_, w) => html`<span class="mono heathead" key=${w}>${w + 1}</span>`)}
    ${rows.map((row, f) => html`${row.block != null && rows[f - 1]?.block !== row.block
        ? html`<span class="heatblock" key=${`block${row.block}`} title=${codonBlocks[row.block]}>${codonBlocks[row.block]}</span>` : null}
      <span class="mono" key=${`label${f}`} title=${row.meaning}>${row.label}</span>
      ${windows.map((m, w) => html`<i key=${`${f}.${w}`} title=${`${row.meaning}; window ${w + 1}: ${m[f].toFixed(3)}`}
        style=${{ background: `color-mix(in srgb, var(${m[f] < 0 ? "--p2" : "--p1"}) ${Math.round(Math.abs(m[f]) / peak * 100)}%, transparent)` }}></i>`)}`)}
  </div>`;
}
