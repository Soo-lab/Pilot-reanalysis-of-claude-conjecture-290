// mc38id web UI: two screens (lineage checker, evidence browser). Vanilla ES module.
// All numbers come from the JSON API at runtime. Missing data is shown as a plain notice.

import { STATE_GLYPHS, STATE_LABELS, PATTERN_DEFS } from "./tokens.js";
import {
  esc,
  fmt,
  similarityPairHtml,
  germlineHtml,
  hotspotHtml,
  spectrumHtml,
  sbs96Html,
  signatureFitHtml,
  expressionGroupHtml,
  expressionSampleHtml,
  sampleTableHtml,
  isOutgroup,
  notRecomputedNote,
} from "./charts.js";

const EVIDENCE_NAMES = [
  "similarity_real", "similarity_shuffled", "germline_discordance", "spectrum",
  "signatures_96", "signature_fit", "expression_by_group", "expression_cpm",
  "hotspots", "groups", "sample_table",
];

const $ = (id) => document.getElementById(id);

// ---------------------------------------------------------------------------
// Fetch helpers
// ---------------------------------------------------------------------------

async function requestJson(url, options) {
  try {
    const res = await fetch(url, options);
    let body = null;
    let unreadable = false;
    try {
      body = await res.json();
    } catch (_err) {
      body = null;
      unreadable = true;
    }
    return { ok: res.ok, status: res.status, body, unreadable };
  } catch (_err) {
    return { ok: false, status: 0, body: null, unreadable: false };
  }
}

/** Plain reason for a failed request. Never says "HTTP 200" for a body that could not be read. */
function failureReason(r) {
  if (r.status === 0) return "The server could not be reached.";
  if (r.unreadable && r.ok) return "The server replied, but the response was unreadable (not valid JSON).";
  if (r.unreadable) return `The server returned HTTP ${r.status}, and the response was unreadable.`;
  if (r.status === 501) return "The server has not implemented this endpoint yet (HTTP 501).";
  return `The server returned HTTP ${r.status}.`;
}

/** Turn a non-200 or network failure into an envelope with available:false. Never fabricates data. */
function envelopeFromFailure(name, r) {
  const reason = failureReason(r);
  return {
    available: false,
    path: `api/evidence/${name}`,
    error: `${reason} No data was read, so nothing is drawn.`,
    mtime_iso: null,
    size: null,
    data: null,
  };
}

async function loadEvidence(name) {
  const r = await requestJson(`api/evidence/${name}`);
  if (!r.ok || !r.body || typeof r.body !== "object") {
    return envelopeFromFailure(name, r);
  }
  return r.body;
}

// ---------------------------------------------------------------------------
// Shared render helpers
// ---------------------------------------------------------------------------

/** The one place a missing or failed file becomes a notice. Draws no chart. */
export function missingNotice(env, label) {
  const path = env && env.path ? env.path : "(path unknown)";
  const error = env && env.error ? env.error : "No reason was given by the server.";
  return `<div class="missing-file" role="status"><p><strong>${esc(label)}</strong> could not be shown.</p>` +
    `<p>Path: <code class="mono">${esc(path)}</code></p><p>Reason: ${esc(error)}</p></div>`;
}

function kvHtml(obj) {
  if (obj === null || obj === undefined) return `<span class="num">${fmt(NaN)}</span>`;
  if (Array.isArray(obj)) {
    if (obj.length === 0) return "none";
    return `<ul>${obj.map((x) => `<li>${kvHtml(x)}</li>`).join("")}</ul>`;
  }
  if (typeof obj === "object") {
    return `<dl>${Object.entries(obj).map(([k, v]) => `<dt>${esc(k)}</dt><dd>${kvHtml(v)}</dd>`).join("")}</dl>`;
  }
  return `<span class="num">${esc(String(obj))}</span>`;
}

// Busy state uses aria-disabled, not the disabled property, so a focused button keeps focus.
// The submit handler checks this attribute and returns early while busy.
function setBusy(button, busy, idleText, busyText) {
  button.setAttribute("aria-disabled", busy ? "true" : "false");
  button.classList.toggle("btn--busy", busy);
  button.setAttribute("aria-busy", busy ? "true" : "false");
  button.textContent = busy ? busyText : idleText;
}

// ---------------------------------------------------------------------------
// Screen 1: lineage checker
// ---------------------------------------------------------------------------

// Two families. "We looked and it is not there": absent. "We could not look": every other state below.
const STATE_WORDS = {
  present: STATE_LABELS.present,
  absent: STATE_LABELS.absent,
  trace: "Trace (below call threshold)",
  not_covered: STATE_LABELS.not_covered,
  contig_absent: "Not covered: contig not in file",
  unknown_from_vcf: "Not covered: unknown from a variants-only VCF",
  error: "Not covered: error while reading",
};

const STATE_CLASS = {
  present: "state-present",
  absent: "state-absent",
  trace: "state-trace",
  not_covered: "state-not-covered",
  contig_absent: "state-not-covered",
  unknown_from_vcf: "state-not-covered",
  error: "state-not-covered",
};

const NOT_COVERED_STATES = new Set(["not_covered", "contig_absent", "unknown_from_vcf", "error"]);

const UNKNOWN_FROM_VCF_TEXT =
  "A variants-only VCF cannot distinguish a site that was examined and found reference from a site that was never covered. This is not evidence either way.";

// Glyphs for every state. The not-covered family all share the circle-slash glyph.
const GLYPHS = {
  ...STATE_GLYPHS,
  contig_absent: "\u2298",
  unknown_from_vcf: "\u2298",
  error: "\u2298",
};

// Thresholds come from the API payload (res.thresholds, or res.evidence.thresholds). Never a literal.
let currentThresholds = null;

/** The VAF threshold a marker fell under: subclonal sites use the subclonal threshold. */
function thresholdFor(m) {
  const t = currentThresholds || {};
  const v = m.clonality === "subclonal" ? t.min_vaf_subclonal : t.min_vaf_clonal;
  return Number.isFinite(v) ? v : null;
}

/** Why a trace marker is trace: names the condition(s) that actually failed, from the payload thresholds. */
function traceReason(m) {
  const t = currentThresholds || {};
  const minAlt = Number.isFinite(t.min_alt_reads) ? t.min_alt_reads : null;
  const thr = thresholdFor(m);
  const altShort = minAlt !== null && Number.isFinite(m.alt_count) && m.alt_count < minAlt;
  const vafLow = thr !== null && Number.isFinite(m.vaf) && m.vaf < thr;
  const parts = [];
  if (altShort) parts.push(`fewer than the ${minAlt} alt reads needed to call`);
  if (vafLow) parts.push(`VAF below the ${fmt(thr, 2)} VAF calling threshold`);
  if (parts.length === 0) return "below the calling threshold; the result does not say which condition failed";
  return parts.join(", and ");
}

/** Marker state cell. Absent is "looked and not there"; every not-covered state is "could not look". */
export function markerStateHtml(m) {
  const state = m.state;
  const word = STATE_WORDS[state] || String(state);
  const glyph = GLYPHS[state];
  const cls = STATE_CLASS[state];
  const depthText = m.depth === null || m.depth === undefined ? fmt(NaN) : String(m.depth);
  const altText = m.alt_count === null || m.alt_count === undefined ? fmt(NaN) : String(m.alt_count);
  // The engine's own reason (m.note) wins over generic wording when it says why a site could not be read.
  const note = typeof m.note === "string" && m.note.trim() ? m.note.trim() : null;
  let detail = "";
  if (state === "absent") {
    detail = `<br>${esc(altText)} alt reads at depth ${esc(depthText)}: strong evidence of absence`;
  } else if (state === "trace") {
    detail = `<br>${esc(altText)} alt reads of ${esc(depthText)} depth: ${esc(traceReason(m))}`;
  } else if (state === "present") {
    detail = `<br>depth ${esc(depthText)}`;
  } else if (state === "not_covered") {
    detail = `<br>depth ${esc(depthText)}: no evidence either way`;
  } else if (state === "contig_absent") {
    detail = `<br>depth ${esc(depthText)}: the contig is not in this file, so the site was not examined. Not evidence of absence.`;
  } else if (state === "unknown_from_vcf") {
    detail = note
      ? `<br>${esc(note)} Not evidence either way.`
      : `<br>${esc(UNKNOWN_FROM_VCF_TEXT)}`;
  } else if (state === "error") {
    detail = `<br>depth ${esc(depthText)}: ${note ? esc(note) : "an error stopped this site being read."} Not evidence of absence.`;
  }
  // Notes that do not replace the generic wording are added on their own line.
  if (note && (state === "not_covered" || state === "contig_absent")) detail += `<br>${esc(note)}`;
  const icon = glyph ? `<span class="state-glyph" aria-hidden="true">${esc(glyph)}</span> ` : "";
  const label = cls ? `<span class="${cls}">${icon}${esc(word)}</span>` : `<span>${esc(word)}</span>`;
  return `${label}${detail}`;
}

/** VAF is shown only when there is depth. Depth 0 or null shows an em dash. */
export function markerVafText(m) {
  if (m.depth === null || m.depth === undefined || m.depth === 0 || m.vaf === null || m.vaf === undefined) {
    return fmt(NaN);
  }
  if (m.state === "not_covered") {
    // A not-covered site has no call. Below min_depth a VAF would read as a measurement from a few reads.
    const minDepth = currentThresholds && Number.isFinite(currentThresholds.min_depth) ? currentThresholds.min_depth : null;
    if (minDepth === null || m.depth < minDepth) return fmt(NaN);
  }
  return fmt(m.vaf, 3);
}

function renderMarkers(markers) {
  if (!markers || markers.length === 0) {
    return `<p>The result contains no Trp53 marker rows.</p>`;
  }
  const rows = markers.map((m) => {
    const coord = `chr${esc(m.chrom)}:${esc(m.pos)}`;
    return `<tr>` +
      `<th scope="row">${esc(m.gene ?? "")} ${esc(m.protein_change ?? "")}</th>` +
      `<td class="mono">${coord} ${esc(m.ref ?? "")}&gt;${esc(m.alt ?? "")}</td>` +
      `<td>${esc(m.group ?? fmt(NaN))}</td>` +
      `<td><span class="num">${esc(m.depth ?? fmt(NaN))}</span></td>` +
      `<td><span class="num">${esc(m.ref_count ?? fmt(NaN))}</span></td>` +
      `<td><span class="num">${esc(m.alt_count ?? fmt(NaN))}</span></td>` +
      `<td><span class="num">${markerVafText(m)}</span></td>` +
      `<td>${markerStateHtml(m)}</td>` +
      `</tr>`;
  }).join("");
  return `<div><table class="evidence-table">` +
    `<caption>Trp53 marker sites with depth, read counts, VAF and state</caption>` +
    `<thead><tr><th scope="col">Marker</th><th scope="col">Coordinate</th><th scope="col">Group</th>` +
    `<th scope="col">Depth</th><th scope="col">Ref reads</th><th scope="col">Alt reads</th>` +
    `<th scope="col">VAF</th><th scope="col">State</th></tr></thead>` +
    `<tbody>${rows}</tbody></table></div>`;
}

function renderPanelsTable(panels) {
  if (!panels || panels.length === 0) return `<p>The result contains no panel rows.</p>`;
  const rows = panels.map((p) => `<tr>` +
    `<th scope="row">${esc(p.group)}</th>` +
    `<td><span class="num">${esc(p.n_sites ?? fmt(NaN))}</span></td>` +
    `<td><span class="num">${esc(p.n_covered ?? fmt(NaN))}</span></td>` +
    `<td><span class="num">${esc(p.n_carried ?? fmt(NaN))}</span></td>` +
    `<td><span class="num">${fmt(p.fraction_carried, 2)}</span></td>` +
    `<td><span class="num">${fmt(p.fraction_of_all, 2)}</span></td>` +
    `<td><span class="num">${fmt(p.jaccard, 3)}</span></td>` +
    `</tr>`).join("");
  return `<div><table class="evidence-table">` +
    `<caption>Per-group panel results</caption>` +
    `<thead><tr><th scope="col">Group</th><th scope="col">Sites</th><th scope="col">Covered</th>` +
    `<th scope="col">Carried</th><th scope="col">Fraction carried</th><th scope="col">Fraction of all sites</th>` +
    `<th scope="col">Jaccard, restricted to the pilot's site set (not a genome-wide Jaccard)</th></tr></thead>` +
    `<tbody>${rows}</tbody></table></div>`;
}

function renderVerdict(res) {
  const v = res.verdict || {};
  const called = v.called === true;
  const box = $("lineage-result");
  const verdictClass = called ? "verdict verdict--called" : "verdict verdict--refused";
  const heading = called ? `Group ${esc(v.group ?? "")}` : "No group called";
  const sub = called
    ? "The tool called a group for this input."
    : "The tool deliberately declined to call a group. This is a correct answer for this input, not an error. The reason below says what could not be determined and why.";
  const confidence = called
    ? `Confidence: <span class="num">${esc(v.confidence ?? "not stated")}</span>`
    : "Confidence: not applicable, no call was made";
  const glyph = called ? "\u2713" : "\u2298";
  const ie = res.input_error;
  const inputErr = ie && typeof ie === "object" && (ie.message || ie.code)
    ? `<p>Input error: ${esc(ie.message || ie.code)}</p>`
    : "";
  currentThresholds = res.thresholds || (res.evidence && res.evidence.thresholds) || null;
  box.innerHTML = `<section class="panel" aria-labelledby="verdict-title">` +
    `<h3 id="verdict-title" class="panel-title">Verdict</h3>` +
    `<div class="${verdictClass}" aria-live="polite">` +
    `<span aria-hidden="true">${glyph}</span> ` +
    `<h4 class="verdict-group">${heading}</h4>` +
    `<p>${esc(sub)}</p>` +
    `<p class="verdict-confidence">${confidence}</p>` +
    `<ul class="verdict-reasons"><li>${esc(v.reason ?? "No reason was given.")}</li></ul>` +
    `${inputErr}</div></section>` +
    renderEvidence(res) +
    renderCaveats(res.caveats);
}

function renderEvidence(res) {
  const v = res.verdict || {};
  const coverageHtml = res.coverage ? kvHtml(res.coverage) : "<p>No coverage summary in the result.</p>";
  const inputHtml = res.input ? kvHtml(res.input) : "<p>No input description in the result.</p>";
  return `<section class="panel" aria-labelledby="evidence-title">` +
    `<h3 id="evidence-title" class="panel-title">Evidence behind this call</h3>` +
    `<p>Rule that fired: <code class="mono">${esc(v.rule ?? "none")}</code></p>` +
    `<h4>Trp53 markers</h4>${renderMarkers(res.markers ?? (res.evidence && res.evidence.markers))}` +
    `<h4>Panels</h4>${renderPanelsTable(res.panels)}` +
    `<h4>Coverage</h4>${coverageHtml}` +
    `<h4>Input</h4>${inputHtml}` +
    `</section>`;
}

function renderCaveats(caveats) {
  if (!caveats || caveats.length === 0) return "";
  return caveats.map((c) => `<div class="caveat">${esc(c)}</div>`).join("");
}

/** Readable text from an error body. error may be a string or {code, message}; detail is a string. */
function errorDetail(body) {
  if (!body || typeof body !== "object") return "";
  const parts = [];
  const e = body.error;
  if (typeof e === "string") {
    parts.push(e);
  } else if (e && typeof e === "object") {
    if (typeof e.message === "string") parts.push(e.message);
    else if (typeof e.code === "string") parts.push(e.code);
  }
  if (typeof body.detail === "string") parts.push(body.detail);
  return parts.join(" ");
}

function renderCheckError(r) {
  const what = r.status === 0
    ? "The server could not be reached."
    : r.unreadable && r.ok
      ? "The server response was unreadable (not valid JSON)."
      : r.unreadable
        ? `The server returned HTTP ${r.status}, and the response was unreadable.`
        : r.ok
          ? "The server replied without a verdict."
          : `The server returned HTTP ${r.status}.`;
  return `<section class="panel" role="status"><h3 class="panel-title">The check did not run</h3>` +
    `<p>No verdict was produced. ${esc(what)} ${esc(errorDetail(r.body))}</p>` +
    `<p>No group was called. This is not a refusal.</p></section>`;
}

function initLineage() {
  const form = $("check-form");
  const submit = $("check-submit");
  const idle = submit.textContent;
  form.addEventListener("submit", async (ev) => {
    ev.preventDefault();
    if (submit.getAttribute("aria-disabled") === "true") return;
    const path = $("bam-path").value.trim();
    const pathErr = $("bam-path-error");
    if (!path) {
      pathErr.textContent = "Enter the path to a BAM, CRAM or VCF file on the server machine.";
      pathErr.hidden = false;
      $("bam-path").setAttribute("aria-invalid", "true");
      $("bam-path").focus();
      return;
    }
    pathErr.hidden = true;
    $("bam-path").removeAttribute("aria-invalid");
    const payload = { path };
    const ref = $("ref-path").value.trim();
    const sample = $("sample-name").value.trim();
    if (ref) payload.ref = ref;
    if (sample) payload.sample = sample;
    setBusy(submit, true, idle, "Checking\u2026");
    $("lineage-result").innerHTML = `<p role="status">Running the lineage check. Large files can take a while.</p>`;
    const r = await requestJson("api/check", {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify(payload),
    });
    setBusy(submit, false, idle, idle);
    if (r.body && typeof r.body === "object" && r.body.verdict) {
      // A complete report is shown whatever the HTTP status: a 422 input_unusable carries the reason and caveats.
      renderVerdict(r.body);
      return;
    }
    $("lineage-result").innerHTML = renderCheckError(r);
  });
}

async function loadServerInputs() {
  const box = $("status-result");
  const r = await requestJson("api/status");
  if (!r.ok || !r.body || !r.body.inputs) {
    box.innerHTML = missingNotice({ path: "api/status", error: failureReason(r) }, "Input status");
    return;
  }
  const rows = Object.entries(r.body.inputs).map(([name, info]) => {
    const present = info && info.exists === true;
    const cell = present
      ? `<span class="state-present"><span class="state-glyph" aria-hidden="true">${esc(STATE_GLYPHS.present)}</span> Present</span>`
      : `<span>Missing</span>`;
    return `<tr><th scope="row">${esc(name)}</th><td class="mono">${esc(info ? info.path : "")}</td><td>${cell}</td>` +
      `<td><span class="num">${esc(info && info.size !== null && info.size !== undefined ? info.size : fmt(NaN))}</span></td></tr>`;
  });
  const missing = Object.entries(r.body.inputs).filter(([, info]) => !(info && info.exists))
    .map(([name, info]) => missingNotice({ path: info ? info.path : name, error: "This input is not present on the server." }, name)).join("");
  box.innerHTML = `<div><table class="evidence-table"><caption>Inputs the server can see</caption>` +
    `<thead><tr><th scope="col">Input</th><th scope="col">Path</th><th scope="col">Status</th><th scope="col">Size (bytes)</th></tr></thead>` +
    `<tbody>${rows.join("")}</tbody></table></div>${missing}`;
}

/** Explains why each group's union becomes a smaller exclusive panel. Figures come from the API fields, never typed here. */
function panelBreakdownHtml(groups, outgroupUnion) {
  const lines = Object.entries(groups).map(([k, g]) => {
    const union = Number(g.union_size);
    const excl = Number(g.exclusive_size);
    if (!Number.isFinite(union) || !Number.isFinite(excl)) return "";
    const dropped = union - excl;
    const byOutgroup = Number.isFinite(Number(g.outgroup_removed)) ? Number(g.outgroup_removed) : 0;
    const byMc38 = dropped - byOutgroup;
    if (dropped <= 0) return `<p class="chart-note">Group ${esc(k)}: no union site is dropped to reach the exclusive panel.</p>`;
    return `<p class="chart-note">Group ${esc(k)}: ${esc(dropped)} of its ${esc(union)} union sites are dropped to reach the exclusive panel. ` +
      `${esc(byOutgroup)} are also carried by an outgroup sample (an unrelated cancer line). They are removed, because a site an unrelated tumour carries is not evidence of MC38 lineage. ` +
      `${esc(byMc38)} are carried by another MC38 group.</p>`;
  }).join("");
  const outNote = Number.isFinite(Number(outgroupUnion))
    ? `<p class="chart-note">Outgroup samples carry ${esc(outgroupUnion)} sites in total. Outgroups add no members and no union sites; they only remove sites from the exclusive panels.</p>`
    : "";
  return lines + outNote;
}

async function loadPanels() {
  const box = $("panels-result");
  const r = await requestJson("api/panels");
  const p = r.body && typeof r.body === "object" ? r.body : null;
  // The API sends the VCF as a nested object: vcf.path. A 503 still carries the body with the real path and error.
  const vcfPath = p && p.vcf && typeof p.vcf.path === "string" ? p.vcf.path : null;
  if (p && p.available === false) {
    box.innerHTML = missingNotice({ path: vcfPath || "api/panels", error: p.error || "The panels could not be derived." }, "Pilot panel derivation");
    return;
  }
  if (!r.ok || !p) {
    box.innerHTML = missingNotice({ path: "api/panels", error: failureReason(r) }, "Pilot panel derivation");
    return;
  }
  const groups = p.groups || {};
  const rows = Object.entries(groups).map(([k, g]) => `<tr><th scope="row">${esc(k)}</th>` +
    `<td>${esc((g.members || []).length)}</td><td><span class="num">${esc(g.union_size ?? fmt(NaN))}</span></td>` +
    `<td><span class="num">${esc(g.exclusive_size ?? fmt(NaN))}</span></td></tr>`).join("");
  box.innerHTML = `<p>Source VCF: <code class="mono">${esc(vcfPath ?? "not stated")}</code> (from cache: ${esc(p.from_cache === true ? "yes" : "no")})</p>` +
    `<div><table class="evidence-table"><caption>Groups derived from the VCF</caption>` +
    `<thead><tr><th scope="col">Group</th><th scope="col">Members</th><th scope="col">Union size</th><th scope="col">Exclusive size</th></tr></thead>` +
    `<tbody>${rows || `<tr><td colspan="4">No groups in the result.</td></tr>`}</tbody></table></div>` +
    panelBreakdownHtml(groups, p.outgroup_union_size) +
    `<h4>Checks</h4>${kvHtml(p.checks ?? null)}` +
    `<h4>Skipped</h4>${kvHtml(p.skipped ?? [])}`;
}

// ---------------------------------------------------------------------------
// Screen 2: evidence browser
// ---------------------------------------------------------------------------

let sampleInfo = new Map();
let sampleGroup = new Map();

// platform_status from the ENA dump, carried on each sample_table row. Wording is fixed here, not invented.
const PLATFORM_STATUS_TEXT = {
  unspecified_in_source: "not stated in source",
  conflicting_in_source: "conflicting in source (unresolved)",
  run_not_in_source: "run not in source table",
  source_unavailable: "source could not be checked",
};

/** Platform text for one sample_table row. A recorded platform is shown as-is; any other status says why it is missing. */
export function platformText(row) {
  const status = row && row.platform_status;
  if (status === "recorded" && row.platform) return String(row.platform);
  if (status && PLATFORM_STATUS_TEXT[status]) return PLATFORM_STATUS_TEXT[status];
  return row && row.platform ? String(row.platform) : "not stated in source";
}

/** Group of a sample from the sample table, or null. Outgroup status is also read from the label inside charts.js. */
function sampleGroupOf(label) {
  return sampleGroup.get(label) ?? null;
}

function infoFor(label) {
  const row = sampleInfo.get(label) || {};
  return {
    study: row.study ?? "not recorded",
    year: row.year ?? "not recorded",
    platform: platformText(row),
  };
}

function buildSampleIndex(env) {
  sampleInfo = new Map();
  sampleGroup = new Map();
  if (!env || !env.available || !env.data) return;
  for (const row of env.data.rows || []) {
    if (row.label) sampleInfo.set(row.label, row);
    if (row.run) sampleInfo.set(row.run, row);
    if (row.label && row.group) sampleGroup.set(row.label, row.group);
  }
}

function renderInto(id, env, label, render) {
  const el = $(id);
  if (!env || !env.available || env.data === null || env.data === undefined) {
    el.innerHTML = missingNotice(env, label);
    return;
  }
  try {
    el.innerHTML = render(env.data);
  } catch (err) {
    el.innerHTML = missingNotice({ path: env.path, error: `The file could not be drawn: ${err.message}` }, label);
  }
}

function renderExpressionSampleSelect(env) {
  const box = $("ev-expr-cpm-body");
  if (!env || !env.available || !env.data) {
    box.innerHTML = missingNotice(env, "Per-sample expression");
    return;
  }
  const cols = Array.isArray(env.data.columns) ? env.data.columns : [];
  const genes = cols.filter((c) => !["label", "type", "total_mapped"].includes(c));
  if (genes.length === 0) {
    box.innerHTML = `<p>The file has no gene columns.</p>`;
    return;
  }
  const options = genes.map((g) => `<option value="${esc(g)}">${esc(g)}</option>`).join("");
  const rows = env.data.rows || [];
  const outPresent = rows.some((r) => isOutgroup(r.label, sampleGroupOf(r.label)));
  const note = notRecomputedNote("expression file", rows.length, outPresent);
  box.innerHTML = note + `<div class="field"><label class="field-label" for="expr-gene">Gene</label>` +
    `<select id="expr-gene" class="field-input">${options}</select></div>` +
    `<div id="expr-sample-chart"></div>`;
  const draw = () => {
    $("expr-sample-chart").innerHTML = expressionSampleHtml(env.data, $("expr-gene").value, (l) => sampleGroup.get(l) || null);
  };
  $("expr-gene").addEventListener("change", draw);
  draw();
}

/** Run one section's render. A throw is shown as a notice in that section only; later sections still render. */
function safeSection(id, label, fn) {
  const el = $(id);
  if (!el) return;
  try {
    fn(el);
  } catch (err) {
    el.innerHTML = missingNotice({ path: id, error: `The section could not be drawn: ${err && err.message ? err.message : "unknown error"}` }, label);
  }
}

function renderEvidenceAll(envs) {
  const byName = Object.fromEntries(EVIDENCE_NAMES.map((n, i) => [n, envs[i]]));
  safeSection("ev-samples-body", "Sample table", () => buildSampleIndex(byName.sample_table));

  const sr = byName.similarity_real;
  const ss = byName.similarity_shuffled;
  safeSection("ev-similarity-body", "Similarity matrices", (el) => {
    const srOk = sr && sr.available && sr.data;
    const ssOk = ss && ss.available && ss.data;
    if (srOk && ssOk) {
      el.innerHTML = similarityPairHtml(sr.data, ss.data, infoFor, sampleGroupOf);
      return;
    }
    // The pair must share one scale: draw neither if either is missing.
    let note = "";
    if (srOk && !ssOk) {
      note = `<p>Real matrix not drawn: the shuffled control is missing, and the two must share one scale.</p>`;
    } else if (!srOk && ssOk) {
      note = `<p>Shuffled control not drawn: the real matrix is missing, and the two must share one scale.</p>`;
    }
    el.innerHTML = (srOk ? "" : missingNotice(sr, "Real similarity matrix")) +
      (ssOk ? "" : missingNotice(ss, "Shuffled negative control")) + note;
  });

  renderInto("ev-hotspots-body", byName.hotspots, "Trp53 hotspot table", (d) => hotspotHtml(d, sampleGroupOf));
  renderInto("ev-spectrum-body", byName.spectrum, "Mutation spectrum", spectrumHtml);
  renderInto("ev-sbs96-body", byName.signatures_96, "96-channel profiles", sbs96Html);
  renderInto("ev-fit-body", byName.signature_fit, "Signature fit", signatureFitHtml);
  renderInto("ev-expr-group-body", byName.expression_by_group, "Expression by group", expressionGroupHtml);
  safeSection("ev-expr-cpm-body", "Per-sample expression", () => renderExpressionSampleSelect(byName.expression_cpm));
  renderInto("ev-germline-body", byName.germline_discordance, "Germline discordance", (d) => germlineHtml(d, sampleGroupOf));
  // The "count of four" caveat quotes the real sample count from the sample table, never a typed number.
  // Counts MC38-labelled rows only: outgroup cancer lines (isOutgroup in charts.js) are not MC38 lineages.
  const sampleCountEl = $("caveat-sample-count");
  const tableRows = byName.sample_table && byName.sample_table.available && byName.sample_table.data
    ? (byName.sample_table.data.rows || []) : [];
  const nMc38 = tableRows.filter((r) => !isOutgroup(r.label, sampleGroupOf(r.label))).length;
  if (sampleCountEl) {
    // Fallback text when the table is missing or has no MC38 rows, so no stale count survives a reload.
    sampleCountEl.textContent = nMc38 > 0 ? `All ${nMc38} MC38-labelled samples in the call` : "The samples in the call";
  }
  renderInto("ev-samples-body", byName.sample_table, "Sample table", (d) => sampleTableHtml(d.rows, d.unmatched_runs, platformText));
  renderInto("ev-groups-body", byName.groups, "Group file", (rows) => {
    const headers = ["sample_label", "run", "group", "note"];
    return `<table class="evidence-table"><thead><tr>${headers.map((h) => `<th scope="col">${h}</th>`).join("")}</tr></thead>` +
      `<tbody>${rows.map((r) => `<tr>${headers.map((h) => `<td>${esc(r[h] ?? "")}</td>`).join("")}</tr>`).join("")}</tbody></table>`;
  });
}

let evidenceLoaded = false;

async function loadEvidenceScreen() {
  if (evidenceLoaded) return;
  $("evidence-status").textContent = "Loading the study results.";
  const envs = await Promise.all(EVIDENCE_NAMES.map(loadEvidence));
  try {
    renderEvidenceAll(envs);
    $("evidence-status").textContent = "Study results loaded.";
  } catch (err) {
    // renderEvidenceAll guards each section; this is only a last resort so the page never stays on "Loading.".
    $("evidence-status").textContent = `Study results could not be drawn: ${err && err.message ? err.message : "unknown error"}`;
  } finally {
    evidenceLoaded = true;
  }
}

// ---------------------------------------------------------------------------
// Tooltip for hover and keyboard focus (cells carry data-tip)
// ---------------------------------------------------------------------------

function initTooltips() {
  const show = (ev) => {
    const target = ev.target.closest && ev.target.closest("[data-tip]");
    if (!target) return;
    const frame = target.closest(".chart-frame");
    const tip = frame && frame.querySelector(".chart-tooltip");
    if (tip) tip.textContent = target.getAttribute("data-tip");
  };
  const hide = (ev) => {
    const target = ev.target.closest && ev.target.closest("[data-tip]");
    if (!target) return;
    const frame = target.closest(".chart-frame");
    const tip = frame && frame.querySelector(".chart-tooltip");
    if (tip) tip.textContent = "";
  };
  document.addEventListener("mouseover", show);
  document.addEventListener("focusin", show);
  document.addEventListener("mouseout", hide);
  document.addEventListener("focusout", hide);
}

// ---------------------------------------------------------------------------
// Navigation
// ---------------------------------------------------------------------------

function showScreen(name) {
  for (const s of ["lineage", "evidence"]) {
    const section = $(`screen-${s}`);
    const btn = $(`nav-${s}`);
    const active = s === name;
    section.hidden = !active;
    // aria-current is removed when inactive, not set to "false".
    if (active) btn.setAttribute("aria-current", "page");
    else btn.removeAttribute("aria-current");
  }
  $(`screen-${name}`).querySelector("h2").focus();
  if (name === "evidence") loadEvidenceScreen();
}

function initNav() {
  $("nav-lineage").addEventListener("click", () => showScreen("lineage"));
  $("nav-evidence").addEventListener("click", () => showScreen("evidence"));
  $("evidence-reload").addEventListener("click", () => {
    evidenceLoaded = false;
    loadEvidenceScreen();
  });
}

/**
 * Roving focus for heatmap cells: one cell is in the tab order, arrow keys move between cells.
 * Keys: Left/Right move one column, Up/Down move one row, Home/End go to the row start/end.
 */
function initGridKeys() {
  document.addEventListener("keydown", (ev) => {
    const cell = ev.target && ev.target.closest && ev.target.closest("rect.heatmap-cell");
    if (!cell) return;
    const grid = cell.closest('svg[role="group"]');
    if (!grid) return;
    const r = Number(cell.getAttribute("data-r"));
    const c = Number(cell.getAttribute("data-c"));
    const cells = Array.from(grid.querySelectorAll("rect.heatmap-cell"));
    const at = (row, col) => cells.find((x) => Number(x.getAttribute("data-r")) === row && Number(x.getAttribute("data-c")) === col);
    const rowCells = cells.filter((x) => Number(x.getAttribute("data-r")) === r);
    const moves = {
      ArrowRight: () => at(r, c + 1),
      ArrowLeft: () => at(r, c - 1),
      ArrowDown: () => at(r + 1, c),
      ArrowUp: () => at(r - 1, c),
      Home: () => rowCells[0],
      End: () => rowCells[rowCells.length - 1],
    };
    const move = moves[ev.key];
    if (!move) return;
    const next = move();
    if (!next) return;
    ev.preventDefault();
    cell.setAttribute("tabindex", "-1");
    next.setAttribute("tabindex", "0");
    next.focus();
  });
}

function boot() {
  // Shared <pattern> defs for group textures. Hidden, zero-size, inserted once.
  // PATTERN_DEFS from tokens.js is the single source of all group and off-scale hatch ids.
  document.body.insertAdjacentHTML("afterbegin",
    `<svg width="0" height="0" focusable="false" aria-hidden="true" style="position:absolute;width:0;height:0;overflow:hidden">${PATTERN_DEFS}</svg>`);
  initNav();
  initLineage();
  initTooltips();
  initGridKeys();
  loadServerInputs();
  loadPanels();
}

boot();
