"use strict";
// Everything from the engine or the user goes into the page as text nodes.

const invoke = (name, args) => window.__TAURI__.core.invoke(name, args);
const $ = (id) => document.getElementById(id);
const SVG = "http://www.w3.org/2000/svg";

let run = null; // { response, conditions, selected }
let generation = 0;
let referenceFile = null; // path of the user's FASTA
let annotationFile = null; // path of the user's GFF3 or GenBank file
const BUILTIN = { human: "Human (GRCh38)", ecoli: "E. coli K-12" };

function el(tag, text, className) {
  const node = document.createElement(tag);
  if (text !== undefined) node.textContent = text;
  if (className) node.className = className;
  return node;
}

function svg(tag, attributes, text) {
  const node = document.createElementNS(SVG, tag);
  for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
  if (text !== undefined) node.textContent = text;
  return node;
}

function canvas(width, height, label) {
  return svg("svg", { width, height, viewBox: `0 0 ${width} ${height}`, role: "img", "aria-label": label });
}

const number = (id) => Number($(id).value);

function conditions() {
  return {
    preset: $("preset").value,
    na_mm: number("na"), k_mm: number("k"), mg_mm: number("mg"),
    dntp_mm: number("dntp"), dna_nm: number("dna"), dmso_pct: number("dmso"),
  };
}

async function request() {
  const file = $("library").files[0];
  const maxScore = number("library-score"); // read before the file is: it may change meanwhile
  const chosen = reference();
  if (file && file.size > 16 * 1024 * 1024) throw "the library is larger than 16 MiB";
  return {
    probe: $("probe-on").checked
      ? {
          tm: [number("probe-tm-min"), number("probe-tm-opt"), number("probe-tm-max")],
          dna_nm: $("probe-dna").value === "" ? null : number("probe-dna"),
        }
      : null,
    sequence: $("sequence").value,
    conditions: conditions(),
    size: [number("size-min"), number("size-opt"), number("size-max")],
    tm: [number("tm-min"), number("tm-opt"), number("tm-max")],
    max_tm_difference: number("tm-diff"),
    gc: [number("gc-min"), number("gc-opt"), number("gc-max")],
    gc_clamp: number("gc-clamp"),
    max_poly_x: number("max-poly-x"),
    product: [number("product-min"), number("product-max")],
    num_return: number("num-return"),
    targets: $("targets").value,
    junctions: junctionRequest(),
    reference: chosen,
    library: file ? { fasta: await file.text(), max_score: maxScore } : null,
  };
}

function status(text, error = false) {
  $("status").textContent = text;
  $("status").className = error ? "error" : "";
}

function setExports(on) {
  $("exports").hidden = !on;
}

const TABS = ["map", "shapes", "melting"];

function openTab(name) {
  for (const tab of TABS) {
    const on = tab === name;
    $(`tab-${tab}`).setAttribute("aria-selected", on);
    $(`tab-${tab}`).tabIndex = on ? 0 : -1;
    $(`panel-${tab}`).classList.toggle("off", !on);
  }
}

function clear() {
  run = null;
  $("table").hidden = $("detail").hidden = $("explain").hidden = true;
  $("warnings").replaceChildren();
  setExports(false);
}

async function design(event) {
  event.preventDefault();
  const mine = ++generation;
  const file = $("library").files[0]?.name;
  clear();
  invoke("cancel", {}); // the previous run, even if this one never reaches the engine
  status("Calculating…");
  $("stop").hidden = false;
  try {
    const sent = await request();
    if (mine !== generation) return;
    const response = await invoke("design", { request: sent });
    if (mine !== generation) return;
    run = { response, conditions: sent.conditions, probe: sent.probe, selected: 0,
      junctions: sent.junctions,
      library: sent.library && { name: file, max_score: sent.library.max_score },
      reference: sent.reference && (BUILTIN[sent.reference.builtin] ?? fileName(sent.reference.file)) };
    show();
  } catch (error) {
    if (mine !== generation) return;
    status(String(error) === "cancelled" ? "Stopped." : `Error: ${error}`, true);
    // What is to be typed or chosen is in a group that may be closed.
    if (/`(junctions|annotation)`/.test(String(error))) $("junction-group").open = true;
  } finally {
    pollGenomes();
    if (mine === generation) $("stop").hidden = true;
  }
}

// What the genome check did: the same pairs as without it are often right.
function checked({ dropped: [primers, pairs], pairs: found, transcripts }) {
  const count = (n, what) => `${n} ${what}${n === 1 ? "" : "s"}`;
  const out = [primers && count(primers, "primer"), pairs && count(pairs, "pair")].filter(Boolean);
  const result = out.length ? `dropped ${out.join(" and ")} that amplify elsewhere`
    : found.length ? "nothing to drop, these pairs amplify nothing else" : "nothing dropped";
  return `Checked against ${run.reference}${transcripts ? " genome and transcripts" : ""}: ${result}.`;
}

function show() {
  const { response } = run;
  const count = response.pairs.length;
  status(count
    ? `${response.id}: ${response.template.length} bp, ${count} ${count === 1 ? "pair" : "pairs"}. Positions counted from 1.`
    : `${response.id}: no pair meets the constraints.`, !count);
  if (run.reference) $("status").textContent += ` ${checked(response)}`;
  $("warnings").replaceChildren(...response.warnings.map((w) => el("li", w)));
  const [forward, reverse, pairs] = response.explain;
  $("explain").querySelector("div").replaceChildren(
    el("p", `Forward: ${forward}`), el("p", `Reverse: ${reverse}`), el("p", `Pairs: ${pairs}`));
  $("explain").hidden = false;
  if (!count) return;
  const body = $("table").querySelector("tbody");
  body.replaceChildren(...response.pairs.map((p, i) => {
    const row = el("tr");
    row.tabIndex = 0;
    const cells = [
      i + 1, p.left, p.right, p.product,
      `${p.tm[0].toFixed(1)} / ${p.tm[1].toFixed(1)}`, p.ta_c.toFixed(1),
    ];
    row.append(...cells.map((c) => el("td", String(c))));
    row.append(...extras(p).map(([, value]) => el("td", value, "print-cell")));
    if (run.probe) row.append(el("td", p.probe ? p.probe.sequence : "", "print-cell"));
    row.append(...qualities(p).map(([, value]) => el("td", value, "print-cell")));
    row.addEventListener("click", () => select(i));
    row.addEventListener("keydown", (e) => {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); select(i); }
    });
    return row;
  }));
  $("table").querySelector(".probe-col").hidden = !run.probe;
  $("table").hidden = false;
  setExports(true);
  // The printed sheet includes the drawings: wait until they are there.
  $("export-pdf").disabled = true;
  sheetHead();
  select(0);
}

function sheetHead() {
  const c = run.conditions;
  const preset = { taq: "StandardTaq", q5: "NebQ5", phusion: "Phusion" }[c.preset];
  const lines = [
    `Primer sheet: ${run.response.id} (${run.response.template.length} bp), ${new Date().toLocaleDateString("en-GB", { day: "numeric", month: "long", year: "numeric" })}`,
    `Polymerase ${preset}; Na⁺ ${c.na_mm} mM, K⁺ ${c.k_mm} mM, ` +
      `Mg²⁺ ${run.response.mg_mm} mM, dNTP ${c.dntp_mm} mM, primer ${c.dna_nm} nM, DMSO ${c.dmso_pct} %`,
  ];
  lines.push("Tm at Primer-BLAST conditions: 50 mM Na⁺, 1.5 mM Mg²⁺, 0.6 mM dNTP, 50 nM primer.");
  if (c.preset !== "taq") {
    lines.push("The preset sets Mg²⁺. Tm and Ta do not match the NEB calculator.");
  }
  if (run.probe) {
    const { tm, dna_nm } = run.probe;
    lines.push(`qPCR probe: Tm ${tm[0]}–${tm[2]} °C (opt ${tm[1]}), ${dna_nm ?? c.dna_nm} nM`);
  }
  if (run.library) {
    lines.push(`Mispriming library: ${run.library.name}, maximum score ${run.library.max_score}`);
  }
  if (run.junctions) {
    const { mode, min_intron, source } = run.junctions;
    const rule = mode === "span" ? "a primer spans a junction"
      : `an intron of at least ${min_intron.toLocaleString("en-US")} bp between the primers`;
    lines.push(`Exon junctions: ${rule}${source.text.trim() ? ` (${source.text.trim()})` : ""}`);
    run.response.pairs.forEach((p, i) => lines.push(`Pair ${i + 1}: ${junctionText(p)}`));
  }
  if (run.reference) {
    const what = run.response.transcripts ? " genome and transcripts" : "";
    lines.push(`Specificity checked against ${run.reference}${what}`);
  }
  $("sheet-head").replaceChildren(...lines.map((line) => el("div", line)));
}

// Shown under the table for the selected pair, and as columns when printed.
function extras(p) {
  return [
    ["Position", `${p.left_at[0]}–${p.right_at[1]}`],
    ["GC F / R (%)", `${p.gc[0].toFixed(0)} / ${p.gc[1].toFixed(0)}`],
    ["ΔG F/R (kcal/mol)", p.cross_dg.toFixed(2)],
    ["Penalty", p.penalty.toFixed(2)],
  ];
}

// The junctions that make a pair miss genomic DNA: those its primers cross,
// and in the intron mode the longest intron between them.
function junctionText(p) {
  const bp = (n) => (n === null ? "" : ` (intron ${n.toLocaleString("en-US")} bp)`);
  const parts = p.junctions.filter((j) => j.by !== "between").map((j) =>
    `${j.by === "left" ? "Forward" : "Reverse"} spans ${j.position}|${j.position + 1}${bp(j.intron_len)}`);
  const longest = Math.max(0, ...p.junctions.filter((j) => j.by === "between").map((j) => j.intron_len ?? 0));
  if (run.junctions.mode === "intron" && longest) {
    parts.push(`Intron of ${longest.toLocaleString("en-US")} bp between the primers`);
  }
  return parts.join("; ");
}

// The same, for the quality rules: printed after the probe.
function qualities(p) {
  const both = ([forward, reverse]) => `${forward} / ${reverse}`;
  return [
    ["Self-complementarity F / R", both(p.self_any)],
    ["At 3′ end F / R", both(p.self_end)],
    ["Cross (any / 3′ end)", both(p.cross)],
    ["G/C in last 5 F / R", both(p.end_gc)],
    ["Tm in your mix F / R", both(p.reaction_tm.map((t) => t.toFixed(1)))],
  ];
}

async function select(index) {
  run.selected = index;
  const current = run;
  const pair = run.response.pairs[index];
  [...$("table").querySelectorAll("tbody tr")].forEach((row, i) =>
    row.setAttribute("aria-selected", i === index));
  $("detail").hidden = false;
  $("detail-title").textContent = `Pair ${index + 1}`;
  const junction = run.junctions ? [["Exon junction", junctionText(pair)]] : [];
  $("facts").replaceChildren(...[...junction, ...extras(pair), ...qualities(pair)].map(([name, value]) => {
    const item = el("div");
    item.append(el("dt", name), el("dd", value, "mono"));
    return item;
  }));
  const probe = pair.probe;
  $("probe-line").hidden = !probe;
  $("probe-line").replaceChildren(...(probe ? [
    el("span", undefined, "key probe"), el("span", "Probe 5'→3' "), el("span", probe.sequence, "mono"),
    el("span", ` positions ${probe.at[0]}–${probe.at[1]}, strand ${probe.reverse ? "−" : "+"}, ` +
      `Tm ${probe.tm.toFixed(1)} °C, GC ${probe.gc.toFixed(0)} %`, "quiet"),
  ] : []));
  $("export-pdf").disabled = true;
  drawMap(pair);
  $("shapes").replaceChildren(el("p", "Calculating…", "quiet"));
  $("melting").replaceChildren(el("p", "Calculating…", "quiet"));
  try {
    const amplicon = current.response.template.slice(pair.left_at[0] - 1, pair.right_at[1]);
    const found = await invoke("details",
      { left: pair.left, right: pair.right, probe: pair.probe?.sequence ?? null, amplicon,
        conditions: current.conditions });
    if (run !== current || current.selected !== index) return;
    $("shapes").replaceChildren(...found.shapes.map(drawShape));
    drawMelting(found.melting);
    $("export-pdf").disabled = false;
  } catch (error) {
    if (run !== current || current.selected !== index) return;
    $("shapes").replaceChildren(el("p", `Error: ${error}`));
    $("melting").replaceChildren();
  }
}

// Template line, amplicon, and both binding sites as arrows pointing 5'→3'.
function drawMap(pair) {
  const length = run.response.template.length;
  const width = 860, margin = 10, span = width - 2 * margin;
  const x = (position) => margin + (position / length) * span;
  const base = pair.probe ? 116 : 101; // the probe has a row of its own
  const root = canvas(width, base + 3, `Amplicon from ${pair.left_at[0]} to ${pair.right_at[1]} of ${length} bp`);
  root.append(svg("line", { x1: margin, x2: width - margin, y1: 52, y2: 52, class: "axis" }));
  root.append(svg("rect", { x: x(pair.left_at[0] - 1), y: 49, height: 6,
    width: Math.max(1, x(pair.right_at[1]) - x(pair.left_at[0] - 1)) }));
  const arrow = (from, to, y, forward, className) => {
    const a = x(from), b = Math.max(x(to), a + 6), tip = Math.min(6, b - a);
    const points = forward
      ? [[a, y - 5], [b - tip, y - 5], [b, y], [b - tip, y + 5], [a, y + 5]]
      : [[b, y - 5], [a + tip, y - 5], [a, y], [a + tip, y + 5], [b, y + 5]];
    root.append(svg("polygon", { points: points.map((p) => p.join(",")).join(" "), class: className }));
  };
  for (const position of run.response.junctions) {
    const used = pair.junctions.some((j) => j.position === position);
    const tick = svg("line", { x1: x(position), x2: x(position), y1: used ? 43 : 47, y2: used ? 61 : 57,
      class: used ? "junction used" : "junction" });
    tick.append(svg("title", {}, `Exon junction ${position}|${position + 1}`));
    root.append(tick);
  }
  arrow(pair.left_at[0] - 1, pair.left_at[1], 36, true, "forward");
  arrow(pair.right_at[0] - 1, pair.right_at[1], 68, false, "reverse");
  if (pair.probe) {
    const { at, reverse } = pair.probe;
    arrow(at[0] - 1, at[1], 99, !reverse, "probe");
  }
  const text = (value, position, y, className) => {
    const anchor = position < length * 0.12 ? "start" : position > length * 0.88 ? "end" : "middle";
    root.append(svg("text", { x: x(position), y, "text-anchor": anchor, class: `mono ${className}` }, value));
  };
  text(`F ${pair.left_at[0]}–${pair.left_at[1]} 5'→3'`, pair.left_at[0] - 1, 22, "forward");
  text(`R ${pair.right_at[1]}–${pair.right_at[0]} 5'→3'`, pair.right_at[1], 88, "reverse");
  root.append(svg("text", { x: margin, y: base, class: "mono" }, "1"));
  root.append(svg("text", { x: width - margin, y: base, "text-anchor": "end", class: "mono" }, String(length)));
  $("map").replaceChildren(root);
}

// A hairpin is one row with arcs; a duplex is two rows, the second 3'→5'.
function drawShape(shape) {
  const figure = el("figure");
  const energy = shape.dg === null ? "no structure" : `ΔG ${shape.dg.toFixed(2)} kcal/mol`;
  figure.append(el("figcaption", `${shape.title}: ${energy}`));
  const step = 11, left = 22;
  const letters = (root, sequence, x0, y, className) => [...sequence].forEach((base, i) =>
    root.append(svg("text", { x: x0 + i * step, y, "text-anchor": "middle", class: `mono ${className}` }, base)));
  const ends = (root, a, b, x0, length, y) => {
    root.append(svg("text", { x: x0 - 14, y, "text-anchor": "middle", class: "mono" }, a));
    root.append(svg("text", { x: x0 + length * step + 3, y, "text-anchor": "middle", class: "mono" }, b));
  };
  const name = shape.title.startsWith("Probe") ? "probe"
    : shape.title.startsWith("Reverse") ? "reverse" : "forward";
  if (shape.second === null) {
    const length = shape.first.length;
    const reach = Math.max(0, ...shape.pairs.map(([i, j]) => Math.abs(j - i)));
    const height = 26 + (reach * step) / 3.2;
    const root = canvas(left * 2 + length * step, height + 8, `${shape.title}, ${energy}`);
    const y = height;
    letters(root, shape.first, left, y, name);
    ends(root, "5'", "3'", left, length, y);
    for (const [i, j] of shape.pairs) {
      const a = left + i * step, b = left + j * step, r = (b - a) / 2;
      root.append(svg("path", { d: `M ${a} ${y - 12} A ${r} ${r * 0.6} 0 0 1 ${b} ${y - 12}`, class: "bond" }));
    }
    figure.append(root);
  } else {
    const bottom = [...shape.second].reverse().join("");
    const n = bottom.length;
    // Slide the lower strand so that the first pair is vertical.
    const offset = shape.pairs.length ? shape.pairs[0][0] - (n - 1 - shape.pairs[0][1]) : 0;
    const top0 = left + Math.max(0, -offset) * step, low0 = left + Math.max(0, offset) * step;
    const width = Math.max(top0 + shape.first.length * step, low0 + n * step) + left;
    const root = canvas(width, 60, `${shape.title}, ${energy}`);
    const lowerName = /reverse/i.test(shape.title) ? "reverse" : "forward";
    letters(root, shape.first, top0, 14, name);
    letters(root, bottom, low0, 52, lowerName);
    ends(root, "5'", "3'", top0, shape.first.length, 14);
    ends(root, "3'", "5'", low0, n, 52);
    for (const [i, j] of shape.pairs) {
      root.append(svg("line", { x1: top0 + i * step, y1: 18, x2: low0 + (n - 1 - j) * step, y2: 40, class: "bond" }));
    }
    figure.append(root);
  }
  return figure;
}

function drawMelting(points) {
  if (!points.length) {
    $("melting").replaceChildren(el("p", "Not calculated: the amplicon has ambiguous bases or is over 100,000 bp.", "quiet"));
    return;
  }
  const width = 860, height = 220, left = 48, right = 10, top = 16, bottom = 30;
  const t0 = points[0].t, t1 = points[points.length - 1].t;
  const peak = points.reduce((a, b) => (b.slope > a.slope ? b : a));
  const high = Math.max(peak.slope, 1e-6);
  const x = (t) => left + ((t - t0) / (t1 - t0)) * (width - left - right);
  const y = (v) => height - bottom - (v / high) * (height - top - bottom);
  const root = canvas(width, height, `Melting curve, peak at ${peak.t.toFixed(1)} °C`);
  root.append(svg("path", { d: `M ${left} ${top} V ${height - bottom} H ${width - right}`, class: "axis" }));
  for (let t = Math.ceil(t0 / 5) * 5; t <= t1; t += 5) {
    root.append(svg("line", { x1: x(t), x2: x(t), y1: height - bottom, y2: height - bottom + 4, class: "axis" }));
    root.append(svg("text", { x: x(t), y: height - bottom + 16, "text-anchor": "middle", class: "mono" }, String(t)));
  }
  root.append(svg("text", { x: width - right, y: height - 2, "text-anchor": "end" }, "°C"));
  root.append(svg("text", { x: left + 4, y: 11 }, `−dθ/dT, max ${high.toFixed(3)} at ${peak.t.toFixed(1)} °C`));
  root.append(svg("polyline", { class: "curve",
    points: points.map((p) => `${x(p.t).toFixed(1)},${y(Math.max(0, p.slope)).toFixed(1)}`).join(" ") }));
  $("melting").replaceChildren(root);
}

async function save(kind) {
  try {
    const saved = await invoke("export", { kind, id: run.response.id, pairs: run.response.pairs });
    if (saved) status(`${kind.toUpperCase()} file saved.`);
  } catch (error) {
    status(`Error: ${error}`, true);
  }
}

$("form").addEventListener("submit", design);
$("stop").addEventListener("click", () => {
  generation++; // also stops a run that is still reading its library
  invoke("cancel", {});
  $("stop").hidden = true;
  status("Stopped.", true);
});
const presetNote = () => {
  $("preset-note").hidden = $("preset").value === "taq";
  $("mg").disabled = $("preset").value !== "taq"; // the preset sets Mg²⁺
};
$("preset").addEventListener("change", presetNote);
presetNote();
for (const kind of ["csv", "tsv", "fasta"]) $(`export-${kind}`).addEventListener("click", () => save(kind));
for (const tab of TABS) {
  $(`tab-${tab}`).addEventListener("click", () => openTab(tab));
  $(`tab-${tab}`).addEventListener("keydown", (e) => {
    const i = TABS.indexOf(tab);
    const to = { ArrowRight: i + 1, ArrowLeft: i - 1 + TABS.length, Home: 0, End: TABS.length - 1 }[e.key];
    if (to === undefined) return;
    e.preventDefault();
    const next = TABS[to % TABS.length];
    openTab(next);
    $(`tab-${next}`).focus();
  });
}
openTab("map");
// A closed group must still say that it holds values other than the defaults.
function markChanged() {
  for (const group of document.querySelectorAll("form details")) {
    const changed = [...group.querySelectorAll("input:not(:disabled)")]
      .some((input) => input.type === "checkbox"
        ? input.checked !== input.defaultChecked : input.value !== input.defaultValue);
    group.classList.toggle("changed", changed
      || (group.id === "reference-group" && $("reference-kind").value !== "none")
      || (group.id === "junction-group" && $("junction-mode").value !== "off"));
  }
}
// The probe fields only count, and are only validated, when a probe is asked for.
function probeFields() {
  for (const input of $("probe-fields").querySelectorAll("input")) input.disabled = !$("probe-on").checked;
}
// What is asked about exon junctions, as the engine side takes it.
function junctionRequest() {
  const mode = $("junction-mode").value;
  if (mode === "off") return null;
  return {
    mode,
    min_intron: mode === "intron" ? number("min-intron") : 1000,
    source: { text: $("junctions").value, file: annotationFile },
  };
}
// Like the probe's, these fields only count when they are shown.
function junctionFields() {
  const mode = $("junction-mode").value;
  $("junction-fields").hidden = mode === "off";
  $("intron-fields").hidden = mode !== "intron";
  $("junctions").disabled = mode === "off";
  $("min-intron").disabled = mode !== "intron";
}
function annotation(path) {
  annotationFile = path;
  $("annotation-file").hidden = path === null;
  $("annotation-name").textContent = path === null ? "" : fileName(path);
}
$("junction-mode").addEventListener("change", () => { junctionFields(); markChanged(); });
junctionFields();
$("annotation-pick").addEventListener("click", async () => {
  try {
    const path = await invoke("pick_annotation", {});
    if (path !== null) annotation(path);
  } catch (error) {
    status(`Error: ${error}`, true);
  }
});
$("annotation-clear").addEventListener("click", () => annotation(null));

// Starting values for qPCR, as `--qpcr` has them.
const QPCR = {
  "product-min": "70", "product-max": "150",
  "size-min": "18", "size-opt": "20", "size-max": "25",
  "tm-min": "59", "tm-opt": "60", "tm-max": "61", "tm-diff": "1",
  "gc-min": "40", "gc-opt": "50", "gc-max": "60",
  "gc-clamp": "1", "max-poly-x": "4",
  na: "0", k: "50", mg: "3", dntp: "0.8",
};
let beforeQpcr = {};
// Ticking writes the preset; unticking undoes it, except in the fields edited
// since.
function qpcr() {
  const on = $("qpcr-on").checked;
  for (const [id, value] of Object.entries(QPCR)) {
    if (on) {
      beforeQpcr[id] = $(id).value;
      $(id).value = value;
    } else if ($(id).value === value) {
      $(id).value = beforeQpcr[id];
    }
  }
  $("qpcr-note").hidden = !on;
  markChanged();
}
// A webview may restore the tick on reload, without what it stands for.
$("qpcr-on").checked = false;
$("qpcr-on").addEventListener("change", qpcr);
$("probe-on").addEventListener("change", () => { probeFields(); markChanged(); });
probeFields();
function libraryButton() {
  $("library-clear").hidden = !$("library").files.length;
  $("library-score").disabled = !$("library").files.length;
}
libraryButton();
$("library").addEventListener("change", () => { libraryButton(); markChanged(); });
$("library-clear").addEventListener("click", () => {
  $("library").value = "";
  libraryButton();
  markChanged();
});
const fileName = (path) => path.split(/[\\/]/).pop();
// What the run is checked against, as the engine side takes it.
function reference() {
  const kind = $("reference-kind").value;
  if (kind === "none") return null;
  if (kind !== "file") return { builtin: kind };
  if (referenceFile === null) {
    $("reference-group").open = true;
    throw "choose a FASTA file, or set Reference genome to None";
  }
  return { file: referenceFile };
}
function referenceKind() {
  const kind = $("reference-kind").value;
  $("reference-file").hidden = kind !== "file";
  // A file is chosen again each time: it may have moved.
  if (kind !== "file") localStorage.setItem("reference", kind);
  markChanged();
}
const remembered = localStorage.getItem("reference");
$("reference-kind").value = Object.hasOwn(BUILTIN, remembered ?? "") ? remembered : "none";
$("reference-kind").addEventListener("change", referenceKind);
$("reference-file").hidden = true;
markChanged();
$("reference-pick").addEventListener("click", async () => {
  try {
    const path = await invoke("pick_reference", {});
    if (path === null) return;
    referenceFile = path;
    $("reference-name").textContent = fileName(path);
  } catch (error) {
    status(`Error: ${error}`, true);
  }
});

// The built-in genomes: one line while one is on its way or has failed.
const WHAT = { human: "human genome", ecoli: "E. coli genome" };
// A genome with its sequences on disk may still lack its transcripts.
const what = (g) => (g.transcripts ? "human transcripts" : WHAT[g.id]);
let polling = null;

function size(bytes) {
  return `${(bytes / 1e6).toFixed(bytes < 1e7 ? 1 : 0)} MB`;
}

function linkButton(text, command, id) {
  const button = el("button", text, "link");
  button.type = "button";
  button.addEventListener("click", () => genomeCommand(command, id));
  return button;
}

function showGenomes(list) {
  const active = ["downloading", "preparing", "waiting"];
  const shown = list.find((g) => g.state === "downloading" || g.state === "preparing")
    ?? list.find((g) => g.state === "failed")
    ?? list.find((g) => g.state === "waiting" && g.error);
  let text = "", action = null;
  if (shown?.state === "downloading") {
    const percent = Math.floor((100 * shown.done) / shown.total);
    text = `Downloading the ${what(shown)}: ${percent}% of ${size(shown.total)}`;
    action = ["Stop", "genome_stop"];
  } else if (shown?.state === "preparing") {
    text = `Preparing the ${what(shown)}…`;
  } else if (shown?.state === "failed") {
    text = `The ${what(shown)} ${shown.transcripts ? "were" : "was"} not downloaded. ${shown.error}`;
    action = ["Retry", "genome_start"];
  } else if (shown) {
    text = `${shown.error}: the ${what(shown)}.`;
  }
  const line = $("download");
  // Rebuilt only on change, so that a click is never lost.
  if (line.dataset.shown !== `${text}|${action}`) {
    line.dataset.shown = `${text}|${action}`;
    line.replaceChildren(el("span", text), ...(action ? [" ", linkButton(...action, shown.id)] : []));
    line.hidden = !shown;
  }
  const stopped = list.filter((g) => g.state === "stopped");
  const ids = stopped.map(what).join();
  if ($("genomes-stopped").dataset.shown !== ids) {
    $("genomes-stopped").dataset.shown = ids;
    $("genomes-stopped").replaceChildren(...stopped.map((g) => {
      const name = what(g)[0].toUpperCase() + what(g).slice(1);
      const row = el("p", `${name} not downloaded `);
      row.append(linkButton("Download", "genome_start", g.id));
      return row;
    }));
  }
  return list.some((g) => active.includes(g.state));
}

async function pollGenomes() {
  clearTimeout(polling);
  try {
    if (showGenomes(await invoke("genomes", {}))) polling = setTimeout(pollGenomes, 1000);
  } catch (error) {
    status(`Error: ${error}`, true);
  }
}

async function genomeCommand(command, id) {
  await invoke(command, { id });
  pollGenomes();
}
pollGenomes();
$("form").addEventListener("input", markChanged);
$("preset").addEventListener("change", markChanged);
// A field that fails validation inside a closed group must become visible.
$("form").addEventListener("invalid", (e) => {
  const group = e.target.closest("details");
  if (group) group.open = true;
}, true);
$("export-pdf").addEventListener("click", () =>
  invoke("print", {}).catch((error) => status(`Error: ${error}`, true)));
