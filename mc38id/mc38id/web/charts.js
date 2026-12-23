// Hand-written inline SVG and HTML builders for the evidence browser.
// No external libraries. Every function returns an HTML string; app.js inserts it.
// Values are never invented: callers pass data taken from the API envelopes.

import {
  sequentialColor,
  bestTextOn,
  GROUP_COLORS,
  GROUP_PATTERN_ID,
  CAPPED_PATTERN_ID,
  SBS96_BLOCK_COLORS,
  TEXT_DARK,
  SEQUENTIAL,
  fixedDomain,
  groupSwatchSvg,
  log10p1,
} from "./tokens.js";

const NO_GROUP = () => null;

export function esc(s) {
  return String(s).replace(/[&<>"']/g, (c) => (
    { "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]
  ));
}

const DASH = "\u2014";

export function fmt(v, digits = 3) {
  return typeof v === "number" && Number.isFinite(v) ? v.toFixed(digits) : DASH;
}

function clamp01(t) {
  return Math.min(1, Math.max(0, t));
}

/**
 * Group key ("A", "B", "C", "outgroup") from a label such as "Group A: anchors (4)" or "out_B16".
 * Anything else is null (callers treat it as unplaced).
 */
export function groupKey(label) {
  const s = String(label);
  if (/^(?:Group )?outgroup\b/i.test(s) || /^out_/i.test(s)) return "outgroup";
  const m = /^(?:Group )?([ABC])\b/.exec(s);
  return m ? m[1] : null;
}

function groupKeyOrUnplaced(label) {
  return groupKey(label) || "unplaced";
}

/**
 * Outgroup test, derived from the data: the sample's group is "outgroup", or its label starts with "out_".
 * Outgroups are unrelated cancer lines used as controls, not MC38. Never a fixed list of names.
 */
export function isOutgroup(label, group) {
  const g = typeof group === "string" ? group.trim().toLowerCase() : "";
  return g === "outgroup" || /^out_/i.test(String(label ?? "").trim());
}

/** Sample name as shown on an axis or in a tooltip. Outgroups carry the words "outgroup, not MC38". */
export function sampleDisplay(label, group) {
  return isOutgroup(label, group) ? `${label} (outgroup, not MC38)` : String(label);
}

/** One line naming the outgroup samples among labels, as controls and not MC38 lineages. Empty when there are none. */
export function outgroupNote(labels, groupOf = NO_GROUP) {
  const outs = [...new Set(labels.filter((l) => isOutgroup(l, groupOf(l))))];
  if (outs.length === 0) return "";
  return `<p class="chart-note">Outgroup samples (${outs.map(esc).join(", ")}) are unrelated cancer lines included as controls, ` +
    `not MC38 lineages. Read them as a yardstick for unrelated tumours, not as MC38 samples.</p>`;
}

/**
 * Plain statement that an analysis was not rerun for the current call. n is its sample count (from its own file).
 * Used where a file still holds the older, smaller call.
 */
export function notRecomputedNote(what, n, hasOutgroup) {
  const outPart = hasOutgroup
    ? "It includes outgroup samples."
    : "The outgroup samples are absent from it, so the outgroups shown in the similarity and hotspot views do not appear here.";
  return `<p class="caveat">Not recomputed for the current call. This ${esc(what)} holds ${esc(n)} samples. ${outPart} ` +
    `results/summary.md records that this analysis was not regenerated.</p>`;
}

/** Pattern id for a group label (texture as well as colour). Ids are defined once, by tokens.js PATTERN_DEFS. */
function patternIdFor(label) {
  return GROUP_PATTERN_ID[groupKey(label) || "unplaced"];
}

/** Legend: one item per group key, swatch from tokens.js groupSwatchSvg(). items: [{key, text}]. */
function legendItems(items) {
  return `<ul class="chart-legend">${items.map(
    ({ key, text }) => `<li>${groupSwatchSvg(key)}${esc(text)}</li>`,
  ).join("")}</ul>`;
}

function tableFromRows(headers, rows) {
  const head = `<tr>${headers.map((h) => `<th scope="col">${esc(h)}</th>`).join("")}</tr>`;
  const body = rows.map((r) => `<tr>${r.map((c) => `<td>${c}</td>`).join("")}</tr>`).join("");
  return `<table class="evidence-table"><thead>${head}</thead><tbody>${body}</tbody></table>`;
}

/** Native <details> toggle around a data table. Gives every chart a non-hover, non-SVG path. */
export function dataToggle(headers, rows, label = "Show data table") {
  return `<details><summary>${esc(label)}</summary>${tableFromRows(headers, rows)}</details>`;
}

function figure(caption, svg, tableHtml) {
  return `<figure class="chart-frame"><figcaption class="chart-caption">${caption}</figcaption>` +
    `${svg}<div class="chart-tooltip" aria-hidden="true"></div>${tableHtml}</figure>`;
}

// ---------------------------------------------------------------------------
// Square similarity-style grid (shared by similarity and germline views)
// ---------------------------------------------------------------------------

function gridSvg(m, o) {
  const n = m.rows.length;
  const c = m.columns.length;
  const cell = o.cell || 22;
  const groupOf = o.groupOf || NO_GROUP;
  // Labels use the monospace 12px heatmap-cell-label style: about 0.6em = 7.2px per character.
  const CHAR = 7.2;
  const rowNames = m.rows.map((r) => sampleDisplay(r, groupOf(r)));
  const colNames = m.columns.map((col) => sampleDisplay(col, groupOf(col)));
  const longestRow = Math.max(0, ...rowNames.map((s) => s.length));
  const longestCol = Math.max(0, ...colNames.map((s) => s.length));
  // Row labels end at left-6 and run leftwards. Column labels rotate -60 deg from top-6: they rise 0.866 per
  // character and run 0.5 per character to the right, so the grid margins grow with the longest label.
  const left = Math.max(130, Math.ceil(longestRow * CHAR) + 12);
  const top = Math.max(130, Math.ceil(longestCol * CHAR * 0.866) + 12);
  const overhangRight = Math.max(0, Math.ceil(longestCol * CHAR * 0.5) - cell / 2);
  const W = left + c * cell + 10 + overhangRight;
  const H = top + n * cell + 10;
  // role="group" so each focusable cell below is exposed to assistive tech. Cells carry role="img".
  let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="group" aria-label="${esc(o.aria)}" focusable="false">`;
  colNames.forEach((col, j) => {
    s += `<text class="heatmap-cell-label" transform="translate(${left + j * cell + cell / 2},${top - 6}) rotate(-60)">${esc(col)}</text>`;
  });
  m.rows.forEach((row, i) => {
    s += `<text class="heatmap-cell-label" x="${left - 6}" y="${top + i * cell + cell / 2 + 4}" text-anchor="end">${esc(rowNames[i])}</text>`;
    m.columns.forEach((col, j) => {
      const v = m.values[i][j];
      const capped = o.isCapped ? o.isCapped(v) : false;
      // Off-scale cells take the hatch (CAPPED_PATTERN_ID). The CSS class also sets it; the attribute keeps it correct without CSS.
      const fill = capped ? `url(#${CAPPED_PATTERN_ID})` : o.colourOf(v);
      const x = left + j * cell;
      const y = top + i * cell;
      const tip = o.tipOf(m.rows[i], col, v, capped);
      const rectClass = capped ? "heatmap-cell heatmap-cell-capped" : "heatmap-cell";
      // Roving tabindex: only the first cell is in the tab order. Arrow keys move between cells (app.js).
      const roving = i === 0 && j === 0 ? "0" : "-1";
      s += `<rect class="${rectClass}" x="${x}" y="${y}" width="${cell - 1}" height="${cell - 1}" fill="${esc(fill)}" ` +
        `role="img" aria-label="${esc(tip)}" tabindex="${roving}" data-r="${i}" data-c="${j}" data-tip="${esc(tip)}"><title>${esc(tip)}</title></rect>`;
      const lbl = o.labelOf ? o.labelOf(v, capped) : null;
      if (lbl) {
        // Inline style, not a fill attribute: the stylesheet rule ".chart text { fill }" would override the attribute.
        // Off-scale labels sit on the hatch, so they get a light halo for legibility.
        const style = capped
          ? `fill:${TEXT_DARK};paint-order:stroke;stroke:${SEQUENTIAL[SEQUENTIAL.length - 1]};stroke-width:3px`
          : `fill:${bestTextOn(fill)}`;
        s += `<text class="heatmap-cell-label" x="${x + (cell - 1) / 2}" y="${y + cell / 2 + 4}" text-anchor="middle" style="${style}">${esc(lbl)}</text>`;
      }
    });
  });
  return s + "</svg>";
}

function rampLegend(lo, hi, label, digits = 2, suffix = "") {
  const steps = 20;
  const w = 240;
  let s = `<svg class="chart" viewBox="0 0 ${w + 40} 40" width="${w + 40}" height="40" role="img" aria-label="${esc(label)}" focusable="false">`;
  for (let k = 0; k < steps; k++) {
    s += `<rect x="${20 + (k * w) / steps}" y="4" width="${w / steps + 0.5}" height="14" fill="${sequentialColor(k / (steps - 1))}"/>`;
  }
  s += `<text x="20" y="34">${esc(fmt(lo, digits))}${esc(suffix)}</text>` +
    `<text x="${20 + w}" y="34" text-anchor="end">${esc(fmt(hi, digits))}${esc(suffix)}</text></svg>`;
  return s;
}

/** Real and shuffled similarity, one shared 0-1 viridis scale. info(label) -> {study, year, platform}. */
export function similarityPairHtml(real, shuffled, info, groupOf = NO_GROUP) {
  const tag = (l) => (isOutgroup(l, groupOf(l)) ? "outgroup, not MC38; " : "");
  const tip = (a, b, v) => {
    const ia = info(a);
    const ib = info(b);
    return `${a} (${tag(a)}study ${ia.study}, year ${ia.year}, platform ${ia.platform}) vs ${b} (${tag(b)}study ${ib.study}, year ${ib.year}, platform ${ib.platform}): Jaccard ${fmt(v, 3)}`;
  };
  const opts = (aria) => ({
    aria,
    groupOf,
    colourOf: (v) => sequentialColor(clamp01(v)),
    tipOf: (r, c, v) => tip(r, c, v),
  });
  const mk = (m, title, aria) => figure(
    esc(title),
    gridSvg(m, opts(aria)),
    dataToggle(["sample", "platform", ...m.columns],
      m.rows.map((r, i) => [esc(sampleDisplay(r, groupOf(r))), esc(info(r).platform), ...m.values[i].map((v) => fmt(v, 3))]),
      `Show data table (${m.rows.length * m.columns.length} cells)`),
  );
  return outgroupNote([...real.rows, ...real.columns], groupOf) +
    `<div class="chart-pair">` +
    mk(real, "Real samples", "Similarity heatmap of real samples, Jaccard index from 0 to 1 on a shared viridis scale") +
    mk(shuffled, "Shuffled negative control", "Shuffled negative control similarity heatmap on the same 0 to 1 scale") +
    `</div><p class="domain">Shared scale, Jaccard index 0 to 1: ${rampLegend(0, 1, "Colour scale legend from 0 to 1")}</p>`;
}

/** Germline discordance on the fixed display domain from tokens.js fixedDomain(10). Cells above it are marked, never clipped. */
export function germlineHtml(m, groupOf = NO_GROUP) {
  const dom = fixedDomain(10);
  const max = dom.max;
  const colourOf = (v) => (Number.isFinite(v) ? sequentialColor(dom.scale(v)) : GROUP_COLORS.unplaced);
  const svg = gridSvg(m, {
    // 30 px pitch: a 12px monospace "88%*" label is about 29 px wide (4 chars x 0.6em x 12px).
    cell: 30,
    groupOf,
    aria: `Germline discordance heatmap on a fixed colour domain from 0% to ${max}%. Cells above ${max}% are off-scale, hatched, and labelled with their true value.`,
    colourOf,
    isCapped: dom.capped,
    labelOf: (v, isCap) => (isCap ? `${fmt(v, 0)}%*` : null),
    tipOf: (r, c, v, isCap) => `${r} vs ${c}: discordance ${fmt(v, 2)}%${isCap ? ` (off-scale, above the ${max}% domain)` : ""}`,
  });
  // Wording matches the shipped hatch treatment (style.css .heatmap-cell-capped). Keep the two in step.
  const legend = `<div class="heatmap-legend">` +
    `<p>Colour scale: 0 to ${max}% discordance, fixed, 10 steps of 1 percentage point. ` +
    `Cells above ${max}% are drawn hatched and labelled with their true value and an asterisk (*).</p>` +
    `<div class="heatmap-legend-ramp" role="img" aria-label="Colour scale from 0% to ${max}%, 10 steps"></div>` +
    `<div class="heatmap-legend-ticks" aria-hidden="true"><span>0%</span><span>${max / 2}%</span><span>${max}%</span></div>` +
    `<div class="heatmap-legend-offscale"><span class="swatch" aria-hidden="true"></span>` +
    `<span>Hatched with *: above ${max}%, true value shown.</span></div>` +
    `</div>`;
  const table = dataToggle(["sample", ...m.columns], m.rows.map((r, i) => [esc(sampleDisplay(r, groupOf(r))), ...m.values[i].map((v) => fmt(v, 2))]), "Show data table (values in %)");
  const special = m.rows.includes("mc38_2023c")
    ? `<p>Observation: mc38_2023c is highly discordant with most other samples. This matrix alone does not explain why; results/summary.md section 6 leaves the unplaced samples unresolved.</p>`
    : "";
  const outPresent = [...m.rows, ...m.columns].some((l) => isOutgroup(l, groupOf(l)));
  const notice = notRecomputedNote("germline discordance matrix", m.rows.length, outPresent);
  return `${notice}${figure("Germline discordance, all sample pairs (percent)", svg, table)}${legend}${special}`;
}

/** A Trp53 call is sub-threshold when genotype says 0/0 but alt reads exist. Only called cells qualify. */
function isSubThreshold(c) {
  if (!c || !c.called) return false;
  const allRef = /^[0.]+([/|][0.]+)*$/.test(c.genotype) && c.genotype.split(/[/|]/).every((a) => a === "0");
  return allRef && c.alt_count > 0;
}

/** Trp53 hotspot table. Shows genotype AND read counts, flags sub-threshold cells, never reads "not called" as zero. */
export function hotspotHtml(data, groupOf = NO_GROUP) {
  const headers = ["site", ...data.samples];
  const outCol = data.samples.map((s) => isOutgroup(s, groupOf(s)));
  const cellInner = (c) => {
    if (!c) return DASH;
    // Inline note inside a cell: .chart-note (no "Caveat:" prefix).
    if (c.parse_error) return `<span class="chart-note">Unreadable cell: ${esc(c.raw)} (${esc(c.parse_error)})</span>`;
    if (!c.called) return `<span class="num">not called</span> <span class="mono">${esc(c.raw)}</span>`;
    const flag = isSubThreshold(c)
      ? `<br><span class="state-trace"><span class="state-glyph" aria-hidden="true">&#9650;</span> Reference genotype, but ${esc(c.alt_count)} alt reads</span>`
      : "";
    return `<span class="mono">${esc(c.genotype)}</span><br>` +
      `ref <span class="num">${esc(c.ref_count)}</span>, alt <span class="num">${esc(c.alt_count)}</span>, ` +
      `depth <span class="num">${esc(c.depth)}</span>, VAF <span class="num">${fmt(c.vaf, 3)}</span>${flag}`;
  };
  const rows = data.rows.map((row) => {
    const label = `${row.gene} ${row.protein_change || ""} chr${row.chrom}:${row.pos} ${row.ref}>${row.alt}`;
    const cells = data.samples.map((s, k) => {
      const inner = cellInner(row.calls[s]);
      // Outgroup columns carry the words in every cell, not only in the header.
      return outCol[k] ? `<span class="chart-note">Outgroup, not MC38</span>${inner}` : inner;
    });
    return [esc(label), ...cells];
  });
  const head = `<tr>${headers.map((h) => `<th scope="col">${esc(h)}</th>`).join("")}</tr>`;
  const body = rows.map((r) => `<tr>${r.map((c, k) => (k === 0 ? `<th scope="row">${c}</th>` : `<td>${c}</td>`)).join("")}</tr>`).join("");
  const subclonal = data.rows.some((row) => data.samples.some((s) => isSubThreshold(row.calls[s])))
    ? `<p class="caveat">Group C's Trp53 R242L marker is SUBCLONAL, with VAF 0.11 to 0.28 across group C (the subclonal call and VAF range are from section 2 of results/summary.md). ` +
      `A flag marks any cell that the pilot's caller genotyped 0/0 (reference) but that still carries alternate reads, at any site, not only R242L. ` +
      `A flag at a site other than R242L is NOT evidence about group C. ` +
      `This tool treats R242L as weaker evidence than the other two markers.</p>`
    : "";
  return `<div><table class="evidence-table"><caption>Trp53 hotspot calls: genotype, read counts, depth and VAF per sample. "not called" means no call, not zero.</caption><thead>${head}</thead><tbody>${body}</tbody></table>` +
    `${outgroupNote(data.samples, groupOf)}${subclonal}</div>`;
}

/** Grouped bars: rows are groups, columns are substitution classes. Values are percentages from the file. */
export function spectrumHtml(t) {
  const classes = t.columns;
  const flat = t.rows.flatMap((r) => r.values).filter(Number.isFinite);
  if (flat.length === 0) {
    // No values at all: say so. Do not draw a scale.
    return figure(
      "Mutation spectrum, percent of each substitution class per group. The T&gt;C class is empty by construction: the RNA-editing filter removes all T&gt;C variants. That empty bar is not biology.",
      "",
      `<p>The file has no spectrum values, so nothing is drawn.</p>`,
    );
  }
  // dataMax is the real largest value (may be 0). The scale falls back to 1 only to avoid dividing by zero.
  const dataMax = Math.max(0, ...flat);
  const scale = dataMax || 1;
  const W = 720;
  const H = 300;
  const L = 50;
  const B = 40;
  const plotW = W - L - 10;
  const plotH = H - B - 20;
  const band = plotW / Math.max(1, classes.length);
  const nRows = Math.max(1, t.rows.length);
  const bw = (band * 0.8) / nRows;
  const y = (v) => 20 + plotH - (Math.max(0, v) / scale) * plotH;
  let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Grouped bar chart: percent of each substitution class for each group. Each class is a category, each bar a group." focusable="false">`;
  s += `<line x1="${L}" y1="20" x2="${L}" y2="${20 + plotH}" stroke="currentColor"/>`;
  s += `<text class="axis" x="${L - 6}" y="26" text-anchor="end">${esc(fmt(dataMax, 1))}</text>`;
  s += `<text class="axis" x="${L - 6}" y="${20 + plotH}" text-anchor="end">0</text>`;
  classes.forEach((cls, j) => {
    const x0 = L + j * band + band * 0.1;
    s += `<text class="axis" x="${L + j * band + band / 2}" y="${H - 14}" text-anchor="middle">${esc(cls)}</text>`;
    t.rows.forEach((row, i) => {
      const v = row.values[j];
      const x = x0 + i * bw;
      const h = Number.isFinite(v) ? plotH - (y(v) - 20) : 0;
      const top = Number.isFinite(v) ? y(v) : 20 + plotH;
      s += `<rect x="${x}" y="${top}" width="${bw - 1}" height="${Math.max(0, h)}" fill="url(#${patternIdFor(row.label)})" data-tip="${esc(`${row.label}, ${cls}: ${fmt(v, 1)}%`)}"><title>${esc(`${row.label}, ${cls}: ${fmt(v, 1)}%`)}</title></rect>`;
      s += `<text class="axis" x="${x + bw / 2}" y="${top - 3}" text-anchor="middle">${esc(fmt(v, 1))}</text>`;
    });
  });
  s += "</svg>";
  const legend = legendItems(t.rows.map((r) => ({ key: groupKeyOrUnplaced(r.label), text: r.label })));
  const table = dataToggle(["group", ...classes], t.rows.map((r) => [esc(r.label), ...r.values.map((v) => fmt(v, 1))]));
  return figure(
    "Mutation spectrum, percent of each substitution class per group. The T&gt;C class is empty by construction: the RNA-editing filter removes all T&gt;C variants. That empty bar is not biology.",
    s + legend,
    table,
  );
}

/** Six-block 96-channel profile, one panel per group. */
export function sbs96Html(t) {
  const BLOCKS = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"];
  const W = 960;
  const H = 190;
  const L = 36;
  const B = 36;
  const plotW = W - L - 10;
  const plotH = H - B - 16;
  return t.columns.map((group, j) => {
    const vals = t.rows.map((r) => r.values[j]);
    const finite = vals.filter(Number.isFinite);
    if (finite.length === 0) {
      return figure(`96-channel profile: ${esc(group)}`, "", `<p>The file has no profile values for ${esc(group)}, so nothing is drawn.</p>`);
    }
    const dataMax = Math.max(0, ...finite);
    const scale = dataMax || 1;
    const w = plotW / t.rows.length;
    let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="96-channel COSMIC profile for ${esc(group)}, six substitution blocks, counts per channel" focusable="false">`;
    s += `<text class="axis" x="${L - 4}" y="22" text-anchor="end">${esc(fmt(dataMax, 0))}</text>`;
    s += `<text class="axis" x="${L - 4}" y="${16 + plotH}" text-anchor="end">0</text>`;
    t.rows.forEach((row, i) => {
      const v = row.values[j];
      const m = /\[([ACGT]>[ACGT])\]/.exec(row.label);
      const cls = m ? m[1] : null;
      const colour = (cls && SBS96_BLOCK_COLORS[cls]) || "#6B6B6B";
      const h = Number.isFinite(v) ? (v / scale) * plotH : 0;
      const x = L + i * w;
      s += `<rect x="${x}" y="${16 + plotH - h}" width="${Math.max(0.5, w - 0.6)}" height="${Math.max(0, h)}" fill="${colour}" data-tip="${esc(`${row.label}: ${fmt(v, 0)}`)}"><title>${esc(`${row.label}: ${fmt(v, 0)}`)}</title></rect>`;
    });
    BLOCKS.forEach((cls, b) => {
      const x = L + (b * 16) * w;
      s += `<text class="axis" x="${x + (16 * w) / 2}" y="${H - 10}" text-anchor="middle">${esc(cls)}</text>`;
    });
    s += "</svg>";
    const table = dataToggle(["channel", "count"], t.rows.map((r) => [esc(r.label), fmt(r.values[j], 0)]));
    return figure(`96-channel profile: ${esc(group)}`, s, table);
  }).join("");
}

/** Signature fit: only non-zero contributions, ranked, per group. */
export function signatureFitHtml(t) {
  if (!t.rows || t.rows.length === 0) {
    return `<div class="chart-frame"><p>The file has no signature rows, so no contributions were read.</p></div>`;
  }
  return t.columns.map((group, j) => {
    const nz = t.rows
      .map((r) => ({ label: r.label, v: r.values[j] }))
      .filter((r) => Number.isFinite(r.v) && r.v !== 0)
      .sort((a, b) => b.v - a.v);
    const count = nz.length;
    const heading = `Signature fit: ${esc(group)}`;
    if (count === 0) {
      return `<div class="chart-frame"><p class="chart-caption">${heading}</p><p>No non-zero signature contributions for this group. Zero-value signatures are not drawn.</p></div>`;
    }
    const max = nz[0].v || 1;
    const rowH = 18;
    const L = 120;
    const W = 560;
    const H = count * rowH + 10;
    let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Ranked bar chart of non-zero signature contributions for ${esc(group)}, ${count} signatures" focusable="false">`;
    nz.forEach((r, i) => {
      const w = ((W - L - 60) * r.v) / max;
      const y = 5 + i * rowH;
      s += `<text class="axis" x="${L - 6}" y="${y + 12}" text-anchor="end">${esc(r.label)}</text>`;
      s += `<rect x="${L}" y="${y}" width="${Math.max(0, w)}" height="${rowH - 5}" fill="${GROUP_COLORS.unplaced}" data-tip="${esc(`${r.label}: ${fmt(r.v, 3)}`)}"><title>${esc(`${r.label}: ${fmt(r.v, 3)}`)}</title></rect>`;
      s += `<text class="axis" x="${L + Math.max(0, w) + 4}" y="${y + 12}">${esc(fmt(r.v, 3))}</text>`;
    });
    s += "</svg>";
    const table = dataToggle(["signature", "contribution"], nz.map((r) => [esc(r.label), fmt(r.v, 3)]));
    return figure(`${heading}, ${count} non-zero (zero-value signatures omitted)`, s, table);
  }).join("");
}

/** Expression by group: rows = groups, columns = genes. Log10(x+1) scale. */
export function expressionGroupHtml(t) {
  const genes = t.columns;
  const groups = t.rows;
  const logs = groups.flatMap((g) => g.values.map((v) => (Number.isFinite(v) ? log10p1(v) : 0)));
  const maxLog = Math.max(1, ...logs);
  const W = Math.max(640, genes.length * (groups.length * 14 + 14) + 80);
  const H = 300;
  const L = 60;
  const B = 60;
  const plotH = H - B - 10;
  const y = (lv) => 10 + plotH - (lv / maxLog) * plotH;
  const band = (W - L - 10) / genes.length;
  const bw = (band * 0.8) / Math.max(1, groups.length);
  let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Expression by group, mean CPM per gene on a log10(x+1) scale. Each gene is a category, each bar a group." focusable="false">`;
  for (let p = 0; p <= Math.ceil(maxLog); p++) {
    const raw = 10 ** p - 1;
    s += `<text class="axis" x="${L - 6}" y="${y(p) + 4}" text-anchor="end">${esc(raw)}</text>`;
  }
  s += `<text class="axis" x="14" y="${10 + plotH / 2}" transform="rotate(-90 14 ${10 + plotH / 2})" text-anchor="middle">log10(x+1) scale, mean CPM</text>`;
  genes.forEach((gene, j) => {
    const x0 = L + j * band + band * 0.1;
    s += `<text class="axis" x="${L + j * band + band / 2}" y="${H - 30}" text-anchor="middle">${esc(gene)}</text>`;
    groups.forEach((g, i) => {
      const v = g.values[j];
      const hasValue = Number.isFinite(v);
      const lv = hasValue ? log10p1(v) : 0;
      const top = y(lv);
      // A blank value is "no value in the file", never a zero. Its bar is empty and its tooltip says so.
      const tip = hasValue
        ? `${g.label}, ${gene}: ${fmt(v, 2)} CPM (log10(x+1) ${fmt(lv, 2)})`
        : `${g.label}, ${gene}: no value in the file`;
      s += `<rect x="${x0 + i * bw}" y="${top}" width="${bw - 1}" height="${10 + plotH - top}" fill="url(#${patternIdFor(g.label)})" data-tip="${esc(tip)}"><title>${esc(tip)}</title></rect>`;
    });
  });
  s += "</svg>";
  const table = dataToggle(["group", ...genes], groups.map((g) => [esc(g.label), ...g.values.map((v) => fmt(v, 2))]));
  return figure(
    "Expression by group. Axis is log10(x+1) scaled mean CPM; the scale compresses large values, so compare bar heights, not ratios.",
    s + legendItems(groups.map((g) => ({ key: groupKeyOrUnplaced(g.label), text: g.label }))),
    table,
  );
}

/** Per-sample expression for one chosen gene. rows: [{label, type, ...genes}]. groupOf(label) -> string|null. */
export function expressionSampleHtml(t, gene, groupOf) {
  const rows = t.rows.filter((r) => Number.isFinite(r[gene]));
  if (rows.length === 0) {
    return `<p>No numeric values for ${esc(gene)} in this file.</p>`;
  }
  const logs = rows.map((r) => log10p1(r[gene]));
  const maxLog = Math.max(1, ...logs);
  const W = 720;
  const rowH = 18;
  const L = 160;
  const H = rows.length * rowH + 30;
  let s = `<svg class="chart" viewBox="0 0 ${W} ${H}" width="${W}" height="${H}" role="img" aria-label="Per-sample expression of ${esc(gene)} in CPM on a log10(x+1) scale" focusable="false">`;
  rows.forEach((r, i) => {
    const lv = log10p1(r[gene]);
    const w = ((W - L - 80) * lv) / maxLog;
    const y = 6 + i * rowH;
    const g = groupOf(r.label);
    const key = g && GROUP_COLORS[g] ? g : "unplaced";
    const tip = `${r.label}: ${fmt(r[gene], 2)} CPM`;
    s += `<text class="axis" x="${L - 6}" y="${y + 12}" text-anchor="end">${esc(r.label)}</text>`;
    s += `<rect x="${L}" y="${y}" width="${Math.max(0, w)}" height="${rowH - 5}" fill="url(#${GROUP_PATTERN_ID[key]})" data-tip="${esc(tip)}"><title>${esc(tip)}</title></rect>`;
    s += `<text class="axis" x="${L + Math.max(0, w) + 4}" y="${y + 12}">${esc(fmt(r[gene], 2))}</text>`;
  });
  s += "</svg>";
  const table = dataToggle(["sample", "type", "CPM"], rows.map((r) => [esc(r.label), esc(r.type ?? DASH), fmt(r[gene], 2)]));
  return figure(`Per-sample ${esc(gene)}, log10(x+1) scaled CPM`, s, table);
}

/** Sample table with the study/year/platform/group join. */
export function sampleTableHtml(rows, unmatched, platformOf = (r) => r.platform ?? DASH) {
  const headers = ["run", "study", "year", "platform", "label", "type", "group", "note"];
  const body = rows.map((r) => [
    esc(r.run ?? DASH), esc(r.study ?? DASH), esc(r.year ?? DASH), esc(platformOf(r)), esc(r.label ?? DASH),
    esc(r.type ?? DASH), esc(r.group ?? "not assigned"), esc(r.note ?? ""),
  ]);
  let note = "";
  if (unmatched && unmatched.length) {
    note = `<p class="caveat">These runs are not in the group file, so they have no group assignment: ${esc(unmatched.join(", "))}.</p>`;
  }
  return `${note}<div>${tableFromRows(headers, body)}</div>`;
}
