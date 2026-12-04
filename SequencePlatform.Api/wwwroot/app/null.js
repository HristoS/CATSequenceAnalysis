import { get, queryString } from "./api.js";
import { HowTo, Message, PageHeader, PanelBar, PlotCaption, Segmented, Workspace, html, useEffect, useMemo, useState } from "./html.js";

// The score null behind find-similar's and localization's p and E (GET /api/null): its cells as the list, one cell's survival curve as the
// view (UI-LAYOUT.md G5). A cell with fewer than thinCell scores can't give p below 1/thinCell, so it is flagged.
const sources = [["genome", "Find similar"], ["fragment", "Localize"], ["permuted", "Control"]];
const sourceHelp = "Find similar scores a hit against the genome cells, localization against the fragment cells. The control pairs genomes " +
  "with shuffled windows; it isn't used for p, only to check the method.";
const thinCell = 1000;
const fixed = v => v.toFixed(3);
// A p as people write it: 0.0021 down to 0.001, then 3.2e-5 (not 10 to a fractional power).
const pText = log10 => (log10 > -3 ? (10 ** log10).toPrecision(2) : (10 ** log10).toExponential(1).replace("e-", "e−"));
const range = (lo, hi) => (lo >= hi ? `${lo}` : `${lo}–${hi}`);
const keyOf = c => `${c.source}|${c.windowSize}|${c.windowsBucket}|${c.offsetsBucket}`;

export function NullPage() {
  const [summary, setSummary] = useState(null);
  const [error, setError] = useState(null);
  const [source, setSource] = useState("genome");
  const [windowSize, setWindowSize] = useState(null);
  const [picked, setPicked] = useState(null);
  useEffect(() => { get("/api/null").then(setSummary).catch(e => setError(e.message)); }, []);

  const ofSource = useMemo(() => (summary?.cells ?? []).filter(c => c.source === source), [summary, source]);
  const sizes = useMemo(() => [...new Set(ofSource.map(c => c.windowSize))].sort((a, b) => a - b), [ofSource]);
  const size = sizes.includes(windowSize) ? windowSize : sizes[0];
  const rows = ofSource.filter(c => c.windowSize === size);
  const cell = rows.find(c => keyOf(c) === picked) ?? null;

  if (error) return html`<${Message} error>${error}<//>`;
  if (!summary) return html`<${Message}>Loading the score null…<//>`;
  if (summary.cells.length === 0) return html`<${PageHeader} title="Score null" /><${Message}>No score null is built yet (Ingest: build-null).<//>`;

  const list = html`<section class="panel stack">
      <${PanelBar} title="Cells" help=${"Each cell holds best-alignment scores of unrelated pairs of one shape: window size, the shorter " +
        "profile's window count and the number of offsets tried. A hit is scored against the cell of its own shape."} />
      <${Segmented} label="Used by" value=${source} onChange=${v => { setSource(v); setPicked(null); }} help=${sourceHelp} options=${sources} />
      <label class="field"><span>Window size</span>
        <select value=${size} onChange=${e => { setWindowSize(Number(e.target.value)); setPicked(null); }}>
          ${sizes.map(s => html`<option key=${s} value=${s}>${s >= 1000 ? `${s / 1000} kbp` : `${s} bp`}</option>`)}
        </select></label>
      <div class="tablewrap"><table class="genetable">
        <thead><tr><th class="num" title="The shorter profile's window count">Windows</th><th class="num" title="Offsets tried">Offsets</th>
          <th class="num">Scores</th><th class="num" title="The highest score of an unrelated pair">Max</th><th class="num" title="The smallest p this cell can give">Min p</th></tr></thead>
        <tbody>${rows.map(c => html`<tr key=${keyOf(c)} class=${keyOf(c) === picked ? "row picked" : "row"} tabIndex="0"
            onClick=${() => setPicked(keyOf(c))} onKeyDown=${e => { if (e.key === "Enter") setPicked(keyOf(c)); }}>
          <td class="num">${range(c.minWindows, c.maxWindows)}</td><td class="num">${range(c.minOffsets, c.maxOffsets)}</td>
          <td class="num">${c.sampleCount.toLocaleString()}${c.sampleCount < thinCell && html` <span class="genemark" title=${`Fewer than ${thinCell.toLocaleString()} scores: p can't go below ${pText(c.minLog10P)}`}>thin</span>`}</td>
          <td class="num mono">${fixed(c.maxScore)}</td><td class="num mono">${pText(c.minLog10P)}</td>
        </tr>`)}</tbody>
      </table></div>
      <p class="hint">${ofSource.length.toLocaleString()} cells for ${sources.find(([s]) => s === source)[1].toLowerCase()}, ${rows.length} at this window size;
        ${ofSource.filter(c => c.sampleCount < thinCell).length} thin. Built ${new Date(summary.builtAt).toLocaleString()}.</p>
    </section>`;

  const views = html`<section class="panel stack">
      <${PlotCaption} title=${cell ? `Windows ${range(cell.minWindows, cell.maxWindows)}, offsets ${range(cell.minOffsets, cell.maxOffsets)}` : "A cell"} />
      ${cell ? html`<${CellView} cell=${cell} />` : html`<div class="zpath empty">Pick a cell in the list to draw how its scores fall off.</div>`}
      <${HowTo}><p>A hit's p is the share of this cell's unrelated pairs that scored at least as high (with 1 added above and below, so it is
        never 0); its E is p times the number of records the search ranked. The curve shows that share for every score: far left, almost
        every pair scores higher; far right, almost none.</p>
        <p>Right of the dashed line fewer than 10 null scores remain, so a p there is only an upper bound, shown with “${"<"}” in the results. A
        hit beyond the highest null score gets the cell's smallest p, 1 / (n + 1): a larger cell lowers that floor.</p><//>
    </section>`;

  return html`<${PageHeader} title="Score null"
      lede="How often unrelated genomes reach a given score: the reference behind every p and E in find-similar and localization." />
    <${Workspace} list=${list} views=${views} />`;
}

function CellView({ cell }) {
  const [curve, setCurve] = useState(null);
  const [error, setError] = useState(null);
  useEffect(() => {
    let live = true;
    setCurve(null); setError(null);
    get(`/api/null/cell${queryString({ source: cell.source, windowSize: cell.windowSize, windowsBucket: cell.windowsBucket, offsetsBucket: cell.offsetsBucket })}`)
      .then(c => { if (live) setCurve(c); }).catch(e => { if (live) setError(e.message); });
    return () => { live = false; };
  }, [keyOf(cell)]);
  if (error) return html`<${Message} error>${error}<//>`;
  if (!curve) return html`<${Message}>Loading the curve…<//>`;
  return html`<${Curve} points=${curve.points} cell=${cell} />
    <p class="hint">${cell.sampleCount.toLocaleString()} scores of unrelated pairs. Half score below ${fixed(cell.median)},
      99% below ${fixed(cell.p99)}, 99.9% below ${fixed(cell.p999)}; the highest ${fixed(cell.maxScore)}.
      A hit above ${fixed(cell.tenthHighest)} gets p as a bound; the smallest p is ${pText(cell.minLog10P)},
      so in a search ranking 10,000 records E can't go below ${(10000 * 10 ** cell.minLog10P).toPrecision(2)}.</p>`;
}

// Score across, log10 p down: the share of null scores at or above each score.
function Curve({ points, cell }) {
  const width = 640, height = 300, left = 52, right = 14, top = 12, bottom = 40;
  const xs = points.map(p => p.score), ys = points.map(p => p.log10P);
  const xMin = Math.min(...xs), xMax = Math.max(...xs, cell.tenthHighest) || 1, yMin = Math.min(...ys, cell.minLog10P);
  const x = v => left + ((v - xMin) / ((xMax - xMin) || 1)) * (width - left - right);
  const y = v => top + (v / (yMin || -1)) * (height - top - bottom);
  const path = points.map((p, i) => `${i ? "L" : "M"}${x(p.score).toFixed(1)},${y(p.log10P).toFixed(1)}`).join("");
  const decades = Array.from({ length: Math.floor(-yMin) + 1 }, (_, i) => -i);
  const xTicks = Array.from({ length: 5 }, (_, i) => xMin + (i * (xMax - xMin)) / 4);
  return html`<figure class="nullcurve"><svg viewBox="0 0 ${width} ${height}" role="img" aria-label="Share of null scores at or above each score">
      ${decades.map(d => html`<g key=${d}><line x1=${left} x2=${width - right} y1=${y(d)} y2=${y(d)} class="grid" />
        <text x=${left - 6} y=${y(d) + 4} text-anchor="end">${d === 0 ? "1" : `1e${d}`}</text></g>`)}
      ${xTicks.map(t => html`<text key=${t} x=${x(t)} y=${height - bottom + 16} text-anchor="middle">${t.toFixed(2)}</text>`)}
      <line x1=${x(cell.tenthHighest)} x2=${x(cell.tenthHighest)} y1=${top} y2=${height - bottom} class="bound" />
      <text x=${x(cell.tenthHighest) + 4} y=${top + 12}>bound from here</text>
      <path d=${path} class="curve" />
      <text x=${left + (width - left - right) / 2} y=${height - 6} text-anchor="middle">score</text>
      <text x=${12} y=${top + (height - top - bottom) / 2} text-anchor="middle" transform=${`rotate(-90 12 ${top + (height - top - bottom) / 2})`}>p</text>
    </svg></figure>`;
}
