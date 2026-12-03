import { get, loadGenes } from "./api.js";
import { FilterBox, HowTo, Message, Pager, Segmented, formatBp, helpText, html, useEffect, useMemo, usePaged, useRef, useState } from "./html.js";
import { drawCurve, useZoom, views } from "./zcurve3d.js";

const rowsPerPage = 25;
const samplesPerWindow = 24;
const featureNames = ["x mean", "y mean", "z mean", "x trend", "y trend", "z trend", "x curvature", "y curvature", "z curvature"];
// The codon layer's 27 per window (codonWindows): codon position 1's 9, position 2's 9, then position 1's axis times position 2's.
const codonFeatureNames = [1, 2].flatMap(p => featureNames.map(n => `${p}: ${n}`))
  .concat(["x", "y", "z"].flatMap(a => ["x", "y", "z"].map(b => `${a}₁ × ${b}₂`)));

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
  return html`<div class="bars">${list.meanWindow.map(v => html`<div class="bar" key=${v.name} title=${v.meaning}>
      <span class="mono">${v.name}</span>
      <div class="track"><i class=${v.value < 0 ? "negative" : "positive"} style=${{ width: `${(Math.abs(v.value) / peak) * 50}%` }}></i></div>
      <span class="mono num">${v.value.toFixed(3)}</span>
    </div>`)}</div>
    <p class="hint">The mean window of this record's ${list.geneCount.toLocaleString()} genes (${list.windowCount.toLocaleString()} windows): each axis over
      codon positions 1 and 2, the bases a protein fixes. Means are coding composition; trend and curvature say how it changes along a window,
      which is what lets a protein find its gene.</p>`;
}

// The record's gene list, the list side of its genes workspace (docs/ui-layout.md G5). The page holds the pick: selected is the picked
// gene's index (null when none), onSelect(gene) changes it, and the page draws that gene's GeneView and highlights it on the path.
export function GenesPanel({ id, selected = null, onSelect = () => {} }) {
  const { list, error } = useGenes(id);
  const sequences = list?.sequences ?? [];
  const genes = useMemo(() => list?.genes ?? [], [list]);
  // One rule per kind, each the best its check found (results/README.md §2): bacteria and archaea the mean −(x + y), viruses the most
  // water-repelling window, eukaryotes a model on the whole profile. Kinds without a checked rule get no cut.
  const cut = list?.membraneLikeCut ?? null;
  const rule = list?.membraneRule ?? "mean";
  const marked = g => cut != null && g.membraneScore != null && g.membraneScore >= cut;
  const scoreTitle = g => rule === "model" ? `membrane score ${g.membraneScore.toFixed(2)}, membrane-like from ${cut}`
    : rule === "peak" ? `most water-repelling window −(x + y) ${g.membraneScore.toFixed(3)}, cut ${cut}`
    : `−(x + y) ${g.membraneScore.toFixed(3)}, cut ${cut}`;
  const paged = usePaged(genes, { size: rowsPerPage,
    text: g => `${g.name ?? ""} ${g.product ?? ""} ${g.familyId ?? ""} ${sequences[g.sequence] ?? ""} ${marked(g) ? "membrane-like" : ""}` });
  useEffect(() => { paged.setNeedle(""); }, [id]);
  const pick = g => onSelect(g);
  const clear = () => onSelect(null);
  const onPage = selected != null && paged.rows.some(g => g.index === selected);

  if (error) return html`<${Message}>${error}<//>`;
  if (!list) return html`<${Message}>Loading the genes…<//>`;
  if (list.geneCount === 0) return html`<${Message}>No genes are stored for this record: the gene layer covers BV-BRC genomes and NCBI-annotated eukaryotes, genes of 50 aa and up.<//>`;

  return html`<${FilterBox} paged=${paged} label=${sequences.length ? "Product or sequence contains" : "Product or family contains"}
      placeholder=${sequences.length ? "e.g. NC_ or kinase" : cut != null ? "e.g. gyrase or membrane-like" : "e.g. gyrase"} />
    <div class="tablewrap"><table>
      <thead><tr><th class="num">#</th>${sequences.length > 0 && html`<th>Sequence</th>`}<th class="num">Position</th><th>Strand</th><th class="num">aa</th><th>Product</th>${cut != null && html`<th>Profile</th>`}</tr></thead>
      <tbody>${paged.rows.map(g => html`<tr key=${g.index}
          class=${selected === g.index ? "row picked" : "row"} tabIndex="0" onClick=${() => pick(g)}
          onKeyDown=${e => { if (e.key === "Enter") pick(g); }}>
        <td class="num">${g.index + 1}</td>
        ${sequences.length > 0 && html`<td class="mono">${sequences[g.sequence] ?? "–"}</td>`}
        <td class="num">${formatBp(g.startBp)}</td>
        <td>${g.strand === "Reverse" ? "−" : "+"}</td>
        <td class="num">${g.residues.toLocaleString()}</td>
        <td title=${g.familyId ?? ""}>${g.name ?? g.product ?? g.familyId ?? "–"}</td>
        ${cut != null && html`<td>${marked(g) && html`<span class="genemark" title=${scoreTitle(g)}>membrane-like</span>`}</td>`}
      </tr>`)}</tbody>
    </table></div>
    ${paged.filtered.length === 0 && html`<${Message}>No gene matches.<//>`}
    <${Pager} paged=${paged} noun="genes" />
    ${cut != null && html`<p class="hint">${membraneHint(rule, cut)} A hint from the profile, not an annotation.</p>`}
    ${selected != null && !onPage && html`<p class="showing">Drawn: gene #${selected + 1}, which isn't on this page.
      <button type="button" onClick=${() => paged.locate(g => g.index === selected)}>Show it in the table</button>
      <button type="button" class="quiet" onClick=${clear}>Clear</button></p>`}`;
}

// What the membrane-like mark means for this kind of organism, with what its check measured (results/README.md §2, 2026-11-22/23).
function membraneHint(rule, cut) {
  if (rule === "peak") return html`Membrane-like: the gene's most water-repelling stretch, read from its stored profile (−(x + y) of its
    most water-repelling window ≥ ${cut}), looks like a membrane protein's. Over 9,600 virus genomes the mark catches 77% of genes named as
    membrane proteins, mostly holins, and 8% of soluble ones, so about half of the marked named genes are membrane proteins.`;
  if (rule === "model") return html`Membrane-like: the gene's whole stored profile (water-repelling stretches, their spread over the gene
    and its length, weighed together) reads like a membrane protein's. On eukaryote genomes it wasn't fitted on, the mark caught about
    85% of genes named as membrane proteins (transporters, permeases) and 9–11% of soluble ones, so about half of the marked named genes
    are membrane proteins. Checked on fungi, plants and animals.`;
  return html`Membrane-like: the gene's stored profile reads as water-repelling (−(x + y) ≥ ${cut}), as membrane proteins' stretches
    are. Over 1,000 bacteria the mark catches 86% of genes named as membrane proteins and 7% of soluble ones, so about two in three
    marked named genes are membrane proteins; in GC-rich genomes it marks more soluble genes (13%). Checked on bacteria and archaea.`;
}

// The running sums inside window k of W positions at t in [-1, 1], from its scaled Legendre moments m0, m1, m2 (one axis):
// W / 2 * (m0 (t + 1) + sqrt(3) m1 (t^2 - 1) / 2 + sqrt(5) m2 (t^3 - t) / 2). Exact at the window's ends.
export function genePath(windows, positions) {
  const points = [[0, 0, 0]], at = [0], marks = [];
  for (const m of windows) {
    const start = points[points.length - 1], from = at[at.length - 1];
    for (let s = 1; s <= samplesPerWindow; s++) {
      const t = -1 + 2 * s / samplesPerWindow;
      points.push(start.map((v, a) => v + positions / 2 *
        (m[a] * (t + 1) + Math.sqrt(3) * m[3 + a] * (t * t - 1) / 2 + Math.sqrt(5) * m[6 + a] * (t * t * t - t) / 2)));
      at.push(from + positions * s / samplesPerWindow);
    }
    marks.push(points.length - 1);
  }
  // Each axis's least-squares line against position: the gene's overall coding composition, which "drift removed" subtracts.
  const n = at.length, meanAt = at.reduce((a, b) => a + b, 0) / n, spread = at.reduce((a, p) => a + (p - meanAt) ** 2, 0) || 1;
  const fits = [0, 1, 2].map(a => {
    const mean = points.reduce((s, p) => s + p[a], 0) / n;
    const slope = points.reduce((s, p, i) => s + (at[i] - meanAt) * (p[a] - mean), 0) / spread;
    return [mean - slope * meanAt, slope];
  });
  return { points, at, marks, fits };
}

// One plot of the record's PlotPair: the page owns View and Drift (viewSet, drift from usePlotSettings), so this draws no toolbar.
export function GeneView({ id, index, viewSet, drift }) {
  const [gene, setGene] = useState(null);
  const [error, setError] = useState(null);
  // Removing the drift leaves a shape about as large as the rebuilt curve's error (gene_curve_check.cs), so the help on the shared Drift
  // switch says to read a drift-removed gene as a sketch.
  const [view, setView] = useState(viewSet?.view ?? "3d");
  useEffect(() => { if (viewSet) setView(viewSet.view); }, [viewSet]);
  const canvas = useRef(null), tip = useRef(null), screen = useRef(null), angles = useRef(views["3d"]), drag = useRef(null);

  useEffect(() => {
    let live = true;
    setGene(null); setError(null);
    get(`/api/sequences/${id}/genes/${index}`).then(g => { if (live) setGene(g); }).catch(e => { if (live) setError(e.message); });
    return () => { live = false; };
  }, [id, index]);
  const shape = useMemo(() => (gene ? genePath(gene.windows, gene.windowPositions) : null), [gene]);

  const redraw = () => {
    if (!shape || !canvas.current) return;
    const points = drift === "kept" ? shape.points : shape.points.map((p, i) => p.map((v, a) => v - (shape.fits[a][0] + shape.fits[a][1] * shape.at[i])));
    screen.current = drawCurve(canvas.current, points, { yaw: angles.current[0], pitch: angles.current[1], zoom: zoomer.zoom.current, marks: shape.marks }).screen;
  };
  const zoomer = useZoom(canvas, redraw, [shape, drift]);
  useEffect(() => { if (view !== "free") angles.current = views[view]; redraw(); }, [shape, drift, view]);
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
    let best = -1, bestDistance = 14 * 14;
    screen.current?.forEach((p, k) => { const d = (p[0] - mx) ** 2 + (p[1] - my) ** 2; if (d < bestDistance) { bestDistance = d; best = k; } });
    if (best < 0) { tip.current.hidden = true; return; }
    tip.current.textContent = `about amino acid ${Math.round(shape.at[best] / 2).toLocaleString()} · window ${Math.max(1, Math.ceil(best / samplesPerWindow))}`;
    tip.current.hidden = false;
    tip.current.style.left = `${Math.min(screen.current[best][0] + 12, r.width - tip.current.offsetWidth - 6)}px`;
    tip.current.style.top = `${Math.max(6, screen.current[best][1] - 14)}px`;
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
    <p class="hint">${`${formatBp(g.startBp)}–${formatBp(g.endBp)} on the ${g.strand === "Reverse" ? "reverse" : "forward"} strand · ` +
      `${g.residues.toLocaleString()} aa · ${formatGc12(gene.windows)} · ${g.windows} windows; rings mark window ends`}</p>
    <${HeatStrip} windows=${strip} peak=${peak} />
    <${HowTo}><p>The gene's Z-curve over codon positions 1 and 2, redrawn from its stored windows alone (no bases): each window's mean,
      trend and curvature give a smooth piece that ends exactly where the true curve does. Between window ends it's an approximation: on
      E. coli genes the worst gap is about 11–13% of the whole path, but about 40% of what's left once the drift (the gene's overall coding
      composition) is removed, so read the drift-removed bends as a sketch.</p>
      <p>x is purine − pyrimidine, y amino − keto, z strong − weak (GC). Mean is the window's average, trend how it changes along the
      window, curvature how that change bends. ${gene.codonWindows
        ? html`The strip shows the 27 stored numbers per window: those 9 for codon position 1 alone (rows "1:") and position 2 alone ("2:"),
          then how often position 1's axis and position 2's go together in a codon (x₁ × y₂ and so on), which nearly fixes the amino acid.
          The curve is drawn from the first 18, weighted by each position's share of the window.`
        : "The strip shows the 9 stored numbers per window over codon positions 1 and 2."} Blue is positive, orange negative, darker
      further from zero.</p><//>`;
}

// One gene's windows as a heat strip: a row per stored feature (9, or the codon layer's 27), a column per window; peak sets full colour,
// so strips shown side by side share one.
export function HeatStrip({ windows, peak }) {
  const names = windows[0]?.length === codonFeatureNames.length ? codonFeatureNames : featureNames;
  return html`<div class="heat" style=${{ gridTemplateColumns: `${names === featureNames ? 110 : 130}px repeat(${windows.length}, minmax(18px, 1fr))` }}>
    <span></span>${windows.map((_, w) => html`<span class="mono heathead" key=${w}>${w + 1}</span>`)}
    ${names.map((name, f) => html`<span class="mono" key=${name}>${name}</span>
      ${windows.map((m, w) => html`<i key=${`${name}${w}`} title=${`${name}, window ${w + 1}: ${m[f].toFixed(3)}`}
        style=${{ background: `color-mix(in srgb, var(${m[f] < 0 ? "--p2" : "--p1"}) ${Math.round(Math.abs(m[f]) / peak * 100)}%, transparent)` }}></i>`)}`)}
  </div>`;
}
