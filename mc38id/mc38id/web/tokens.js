// mc38id design tokens for hand-written inline SVG charts.
// Plain ES module, no dependencies. Every colour here is paired with a label,
// number, or glyph at the call site; colour is never the only encoding.

// ---------------------------------------------------------------------------
// SEQUENTIAL SCALES
// Source: viridis and cividis, as published by matplotlib (van der Walt & Smith,
// viridis; Nuñez et al. 2018, cividis). Sampled at 10 discrete stops.
// Both are perceptually uniform and colour-vision-deficiency safe.
// ---------------------------------------------------------------------------

/** Viridis, 10 discrete stops, dark purple (low) to yellow (high). */
export const VIRIDIS = [
  "#440154", "#482878", "#3e4989", "#31688e", "#26828e",
  "#1f9e89", "#35b779", "#6ece58", "#b5de2b", "#fde725",
];

/** Cividis, 10 discrete stops, dark blue (low) to yellow (high). */
export const CIVIDIS = [
  "#00204d", "#00336f", "#39486b", "#575c6d", "#707173",
  "#8a8779", "#a69d75", "#c4b56c", "#e4cf5b", "#ffea46",
];

/** Default sequential scale used by the similarity heatmaps. */
export const SEQUENTIAL = VIRIDIS;

/**
 * Discrete sequential colour for t in [0, 1]. t is clamped.
 * Returns one of the stops in SEQUENTIAL (no interpolation, so adjacent
 * values with the same bin share a colour and the legend can list the stops).
 * @param {number} t
 * @param {string[]} [stops=SEQUENTIAL]
 * @returns {string} hex colour
 */
export function sequentialColor(t, stops = SEQUENTIAL) {
  const x = Number.isFinite(t) ? Math.min(1, Math.max(0, t)) : 0;
  const i = Math.min(stops.length - 1, Math.floor(x * stops.length));
  return stops[i];
}

// ---------------------------------------------------------------------------
// DIVERGING SCALE
// Source: ColorBrewer RdBu 11-class (Brewer, Harrower & Sheesley). Blue to red
// through a neutral near-white midpoint. Red-green is never used.
// ---------------------------------------------------------------------------

/** RdBu 11-class, index 0 = dark red (negative), 5 = neutral, 10 = dark blue (positive). */
export const DIVERGING = [
  "#67001f", "#b2182b", "#d6604d", "#f4a582", "#fddbc7",
  "#f7f7f7",
  "#d1e5f0", "#92c5de", "#4393c3", "#2166ac", "#053061",
];

/**
 * Diverging colour for t in [-1, 1]. Values are clamped; 0 is the neutral midpoint.
 * @param {number} t
 * @returns {string} hex colour
 */
export function divergingColor(t) {
  const x = Number.isFinite(t) ? Math.min(1, Math.max(-1, t)) : 0;
  const n = DIVERGING.length;
  const i = Math.min(n - 1, Math.floor((x + 1) / 2 * n));
  return DIVERGING[i];
}

// ---------------------------------------------------------------------------
// CATEGORICAL
// Source: Okabe & Ito (2008), colour-blind safe 8-colour universal palette.
// https://jfly.uni-koeln.de/color/
// ---------------------------------------------------------------------------

export const OKABE_ITO = [
  "#E69F00", // orange
  "#56B4E9", // sky blue
  "#009E73", // bluish green
  "#F0E442", // yellow
  "#0072B2", // blue
  "#D55E00", // vermilion
  "#CC79A7", // reddish purple
  "#000000", // black
];

/** Group colours. Each group also has a text label and shape at the call site. */
export const GROUP_COLORS = {
  A: OKABE_ITO[4],        // blue
  B: OKABE_ITO[5],        // vermilion
  C: OKABE_ITO[2],        // bluish green
  unplaced: "#6B6B6B",    // neutral grey (not a group)
  outgroup: OKABE_ITO[6], // reddish purple
};

// ---------------------------------------------------------------------------
// MUTATIONAL SIGNATURES (96-channel SBS)
// Six substitution classes built from Okabe-Ito hues. Each bar block still
// carries a text label. C>G uses near-black so it is distinct from the
// blue/grey neighbours in greyscale.
// ---------------------------------------------------------------------------

// Every value must be >= 3:1 against BOTH the white light surface and the dark
// surface (#1a1e23, style.css prefers-color-scheme: dark). The bars use one fixed
// palette in both schemes, so no colour may depend on the surface alone.
// Measured (white / dark): C>A 4.70 / 3.56, C>G 4.26 / 3.94, C>T 3.87 / 4.33,
// T>A 4.54 / 3.69, T>C 3.42 / 4.90, T>G 3.06 / 5.47.
// C>G was #222222: 15.91 on white but 1.05 on dark, so it was invisible in dark mode.
// The six blocks are told apart by hue and by their text labels under each block.
export const SBS96_BLOCK_COLORS = {
  "C>A": "#1F7AB0", // was #56B4E9, 2.31:1 on white
  "C>G": "#9467BD", // purple; was #222222 (1.05:1 on dark)
  "C>T": "#D55E00",
  "T>A": "#767676", // was #B0B0B0, 2.17:1 on white
  "T>C": "#009E73",
  "T>G": "#CC79A7",
};

// ---------------------------------------------------------------------------
// STATUS STATES
// Never colour alone: each state also gets a text label and glyph.
// glyph suggestions: present "●", absent "○", trace "◐", not_covered "⊘".
// Fill colours are chosen so that text on them meets 4.5:1 via bestTextOn.
// ---------------------------------------------------------------------------

// All >= 3:1 against the white surface. Measured: present 5.19, absent 8.12,
// trace 5.93, not_covered 4.54. absent was white (1.00:1) and is now a dark muted ink.
export const STATE_COLORS = {
  present: "#0072B2",     // blue, solid
  absent: "#4B5058",      // muted ink, hollow glyph
  trace: "#8A5A00",       // dark amber, half
  not_covered: "#767676", // grey, hatched
};

export const STATE_GLYPHS = {
  present: "\u25CF",
  absent: "\u25CB",
  trace: "\u25D0",
  not_covered: "\u2298",
};

export const STATE_LABELS = {
  present: "Present",
  absent: "Absent",
  trace: "Trace",
  not_covered: "Not covered",
};

// ---------------------------------------------------------------------------
// TEXT TOKENS (must match the CSS custom properties in style.css)
// ---------------------------------------------------------------------------

export const TEXT_DARK = "#111111";
export const TEXT_LIGHT = "#FFFFFF";

// ---------------------------------------------------------------------------
// HELPERS
// ---------------------------------------------------------------------------

function hexToRgb(hex) {
  const h = hex.replace("#", "");
  const full = h.length === 3 ? h.split("").map((c) => c + c).join("") : h;
  const n = parseInt(full, 16);
  return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
}

function relativeLuminance(hex) {
  const [r, g, b] = hexToRgb(hex).map((v) => {
    const c = v / 255;
    return c <= 0.03928 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4);
  });
  return 0.2126 * r + 0.7152 * g + 0.0722 * b;
}

/**
 * WCAG 2.1 contrast ratio between two hex colours. Range 1 to 21.
 * @param {string} hex1
 * @param {string} hex2
 * @returns {number}
 */
export function contrastRatio(hex1, hex2) {
  const l1 = relativeLuminance(hex1);
  const l2 = relativeLuminance(hex2);
  const hi = Math.max(l1, l2);
  const lo = Math.min(l1, l2);
  return (hi + 0.05) / (lo + 0.05);
}

/**
 * Pick the dark or light text token that contrasts better with a background.
 * Used for heatmap cell labels over viridis/cividis cells.
 * @param {string} bgHex
 * @returns {string} TEXT_DARK or TEXT_LIGHT
 */
export function bestTextOn(bgHex) {
  return contrastRatio(bgHex, TEXT_DARK) >= contrastRatio(bgHex, TEXT_LIGHT)
    ? TEXT_DARK
    : TEXT_LIGHT;
}

/**
 * Percentile-capped domain for skewed data (e.g. germline discordance with one
 * ~90% outlier). Returns the domain plus a flag per value so out-of-range cells
 * can be drawn with a hatch/label and reported, never silently clipped.
 *
 * Treatment: domain = [0, value at hiPct]; values above it are "capped" and
 * must be flagged in-cell (e.g. "91%*") and explained in the chart legend.
 * @param {number[]} values
 * @param {number} [hiPct=0.95] upper percentile in [0, 1]
 * @returns {{min:number, max:number, capped:(v:number)=>boolean, scale:(v:number)=>number}}
 */
export function cappedDomain(values, hiPct = 0.95) {
  const finite = values.filter(Number.isFinite).slice().sort((a, b) => a - b);
  const min = 0;
  if (finite.length === 0) {
    return { min, max: 1, capped: () => false, scale: () => 0 };
  }
  const idx = Math.min(finite.length - 1, Math.max(0, Math.ceil(hiPct * finite.length) - 1));
  const max = finite[idx] > 0 ? finite[idx] : 1;
  return {
    min,
    max,
    capped: (v) => Number.isFinite(v) && v > max,
    scale: (v) => Math.min(1, Math.max(0, (v - min) / (max - min))),
  };
}

/**
 * FIXED domain for the germline chart: 0 to `hi` (percent units, same as the
 * values in germline_discordance.tsv). Every value above `hi` is reported as
 * capped; the caller must draw it with the off-scale treatment (PATTERN id
 * "mc38-pat-capped") and label it with its real value and an asterisk.
 * Nothing is clipped silently. Scale is linear; sequentialColor() bins it into
 * the 10 stops, so with hi = 10 each stop covers 1 percentage point.
 * Same shape as cappedDomain(): { min, max, capped(v), scale(v) }.
 * @param {number} [hi=10] upper bound of the scale, in the same units as the values
 * @returns {{min:number, max:number, capped:(v:number)=>boolean, scale:(v:number)=>number}}
 */
export function fixedDomain(hi = 10) {
  const max = Number.isFinite(hi) && hi > 0 ? hi : 1;
  return {
    min: 0,
    max,
    capped: (v) => Number.isFinite(v) && v > max,
    scale: (v) => (Number.isFinite(v) ? Math.min(1, Math.max(0, v / max)) : 0),
  };
}

// ---------------------------------------------------------------------------
// PATTERNS (texture as well as hue)
// SVG <pattern> fills. Each chart SVG must include PATTERN_DEFS once as its
// first child so url(#id) resolves. Bars take fill="url(#mc38-pat-A)" etc.
// Tile is 6x6 user units: legible down to ~6px bar width. Ink is chosen for
// contrast against the group colour, so the look is the same in light and dark
// mode (bars sit on the fixed group colour, not a themed one).
// ---------------------------------------------------------------------------

const PAT_TILE = 6;

function patternDef(id, bg, ink, body) {
  return `<pattern id="${id}" patternUnits="userSpaceOnUse" width="${PAT_TILE}" height="${PAT_TILE}">` +
    `<rect width="${PAT_TILE}" height="${PAT_TILE}" fill="${bg}"/>` +
    `<g stroke="${ink}" stroke-width="1.4" fill="${ink}">${body}</g></pattern>`;
}

/** Pattern ids by group key. Use as fill="url(#<id>)". */
export const GROUP_PATTERN_ID = {
  A: "mc38-pat-A",             // diagonal hatch  (/)
  B: "mc38-pat-B",             // dots
  C: "mc38-pat-C",             // cross-hatch     (+)
  unplaced: "mc38-pat-unplaced", // horizontal lines
  outgroup: "mc38-pat-outgroup", // vertical lines
};

/** Id for the off-scale (above fixed domain) germline cell. */
export const CAPPED_PATTERN_ID = "mc38-pat-capped";

const inkOn = (bg) => bestTextOn(bg);

/**
 * All pattern definitions as one <defs> string. Insert as the first child of
 * every chart <svg>. Duplicate identical ids across SVGs are harmless.
 */
export const PATTERN_DEFS = "<defs>" + [
  patternDef(GROUP_PATTERN_ID.A, GROUP_COLORS.A, inkOn(GROUP_COLORS.A),
    `<path d="M-1,4 L4,-1 M2,7 L7,2" fill="none"/>`),
  patternDef(GROUP_PATTERN_ID.B, GROUP_COLORS.B, inkOn(GROUP_COLORS.B),
    `<circle cx="1.5" cy="1.5" r="1" stroke="none"/><circle cx="4.5" cy="4.5" r="1" stroke="none"/>`),
  patternDef(GROUP_PATTERN_ID.C, GROUP_COLORS.C, inkOn(GROUP_COLORS.C),
    `<path d="M3,0 V6 M0,3 H6" fill="none" stroke-width="1"/>`),
  patternDef(GROUP_PATTERN_ID.unplaced, GROUP_COLORS.unplaced, inkOn(GROUP_COLORS.unplaced),
    `<path d="M0,3 H6" fill="none"/>`),
  patternDef(GROUP_PATTERN_ID.outgroup, GROUP_COLORS.outgroup, inkOn(GROUP_COLORS.outgroup),
    `<path d="M3,0 V6" fill="none"/>`),
  patternDef(CAPPED_PATTERN_ID, SEQUENTIAL[SEQUENTIAL.length - 1], "#000000",
    `<path d="M-1,4 L4,-1 M2,7 L7,2 M-1,-1 L7,7" fill="none" stroke-width="1.2"/>`),
].join("") + "</defs>";

/**
 * Helper for a legend swatch: a 14x14 SVG filled with a group's pattern.
 * Requires PATTERN_DEFS in the page (any chart SVG on the page).
 * @param {keyof typeof GROUP_PATTERN_ID} key
 * @returns {string} HTML
 */
export function groupSwatchSvg(key) {
  const id = GROUP_PATTERN_ID[key] || GROUP_PATTERN_ID.unplaced;
  return `<svg class="swatch" width="14" height="14" viewBox="0 0 14 14" aria-hidden="true" focusable="false"><rect width="14" height="14" fill="url(#${id})"/></svg>`;
}

/**
 * Log scale for values spanning 0 to ~5000 (gene expression CPM).
 * Uses log10(x + 1). Axis titles using it MUST say "log10(x+1) scale".
 * @param {number} x
 * @returns {number}
 */
export function log10p1(x) {
  return Math.log10(Math.max(0, x) + 1);
}
