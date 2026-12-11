// Interactive SVG charts for the project site. No dependencies.
// Data: site/data/viz.json (built by tools/build_site_data.py from archived results).
"use strict";
const C = { c1: "#338ced", c2: "#e76624", c3: "#00a888", ink: "#efefef", ink2: "#9c9c9c", grid: "#303030", axis: "#474747", surface: "#191919",
  good: "#0aac23", warn: "#fbb315", crit: "#dc3c3d", none: "#8a8a8a" };
const NS = "http://www.w3.org/2000/svg";

function el(tag, attrs = {}, parent) {
  const e = document.createElementNS(NS, tag);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (parent) parent.appendChild(e);
  return e;
}
function txt(parent, x, y, s, attrs = {}) { const t = el("text", { x, y, ...attrs }, parent); t.textContent = s; return t; }

// ---- shared tooltip ----
const tip = document.createElement("div"); tip.id = "tip"; document.addEventListener("DOMContentLoaded", () => document.body.appendChild(tip));
function showTip(ev, html) {
  tip.innerHTML = html; tip.style.display = "block";
  const pad = 14, w = tip.offsetWidth, h = tip.offsetHeight;
  let x = ev.clientX + pad, y = ev.clientY + pad;
  if (x + w > innerWidth - 8) x = ev.clientX - w - pad;
  if (y + h > innerHeight - 8) y = ev.clientY - h - pad;
  tip.style.left = x + "px"; tip.style.top = y + "px";
}
function hideTip() { tip.style.display = "none"; }
function hover(node, html) {
  node.style.cursor = "default";
  node.addEventListener("mousemove", e => showTip(e, typeof html === "function" ? html() : html));
  node.addEventListener("mouseleave", hideTip);
}
function scale(d0, d1, r0, r1) { return v => r0 + (v - d0) / (d1 - d0) * (r1 - r0); }
function svgIn(id, w, h) {
  const host = document.getElementById(id); if (!host) return null;
  host.innerHTML = "";
  return el("svg", { viewBox: `0 0 ${w} ${h}`, role: "img" }, host);
}
function xAxis(svg, x, ticks, y, fmt = v => v, label) {
  for (const t of ticks) {
    el("line", { x1: x(t), x2: x(t), y1: y, y2: y + 4, stroke: C.axis }, svg);
    txt(svg, x(t), y + 16, fmt(t), { "text-anchor": "middle" });
  }
  if (label) txt(svg, (x(ticks[0]) + x(ticks[ticks.length - 1])) / 2, y + 32, label, { "text-anchor": "middle" });
}
function vgrid(svg, x, ticks, y0, y1) { for (const t of ticks) el("line", { x1: x(t), x2: x(t), y1: y0, y2: y1, stroke: C.grid }, svg); }

// ---- 1. Survey funnel (horizontal bars; magnitude job) ----
function chartFunnel(id) {
  const rows = [
    ["Linked tracks (Phase 1)", 633, "All tracks linked over 16.01 deg² of EES VIS stacks"],
    ["Unidentified tracks", 612, "Not matched to any known object (21 known TNOs were recovered)"],
    ["Kept after visual vetting", 565, "Passed frozen vetting rules 1–4; 47 rejected"],
    ["Single-exposure distance fit", 177, "Kept candidates with a single-exposure fit; method validated on 21 known TNOs (p = 0.64)"],
    ["Distance with ≥ 3σ curvature", 86, "24–59 AU (±25 %); biased low by selection"],
    ["Grade B (NISP support in a valid bin)", 195, "Phase 2: population-level evidence, not individual confirmation"],
    ["Grade A (DECam rediscovery, gate passed)", 0, "The DECam method gate failed (2/6), so no grade A is possible"],
  ];
  const W = 760, rowH = 34, L = 280, R = 60, H = rows.length * rowH + 30;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 650, L, W - R);
  vgrid(svg, x, [0, 200, 400, 600], 4, H - 26);
  rows.forEach(([lab, v, note], i) => {
    const y = 6 + i * rowH;
    txt(svg, L - 10, y + 17, lab, { "text-anchor": "end", class: "lbl" });
    const w = Math.max(0, x(v) - L);
    const bar = el("path", { d: roundedBar(L, y + 6, w, 16), fill: i >= 5 ? C.c3 : C.c1 }, svg);
    txt(svg, L + w + 6, y + 18, v, { class: "lbl" });
    const hit = el("rect", { x: 0, y, width: W, height: rowH, fill: "transparent" }, svg);
    hover(hit, `<b>${lab}</b>: ${v}<br>${note}`);
  });
  xAxis(svg, x, [0, 200, 400, 600], H - 26, v => v);
}
function roundedBar(x, y, w, h, r = 4) { // 4px rounded data-end, square at the baseline
  if (w <= 0) return `M${x},${y}h0v${h}h0z`;
  r = Math.min(r, w, h / 2);
  return `M${x},${y}h${w - r}a${r},${r} 0 0 1 ${r},${r}v${h - 2 * r}a${r},${r} 0 0 1 -${r},${r}h-${w - r}z`;
}

// ---- 2. NISP calibration per VIS bin (dot plot, three named series) ----
function chartNisp(id, bins) {
  const W = 760, H = 300, L = 120, R = 30, T = 20, B = 46;
  const svg = svgIn(id, W, H); if (!svg) return;
  const y = scale(0, 1, H - B, T);
  const band = (W - L - R) / bins.length;
  for (const t of [0, .25, .5, .75, 1]) { el("line", { x1: L, x2: W - R, y1: y(t), y2: y(t), stroke: C.grid }, svg); txt(svg, L - 8, y(t) + 4, Math.round(t * 100) + "%", { "text-anchor": "end" }); }
  txt(svg, 14, (T + H - B) / 2, "NISP detection rate", { transform: `rotate(-90 14 ${(T + H - B) / 2})`, "text-anchor": "middle" });
  el("line", { x1: L, x2: W - R, y1: y(0.05), y2: y(0.05), stroke: C.ink2, "stroke-dasharray": "4 4" }, svg);
  txt(svg, L + 4, y(0.05) - 5, "5 % blank limit");
  const series = [["p_obs", "Candidates", C.c1, "n_real"], ["p_r", "Injections", C.c3, "n_inj"], ["p_b", "Blank positions", C.c2, "n_blank"]];
  bins.forEach((b, i) => {
    const cx = L + band * (i + .5);
    txt(svg, cx, H - B + 18, b.bin, { "text-anchor": "middle", class: "lbl" });
    txt(svg, cx, H - B + 34, b.valid ? "✓ valid bin" : "✕ not valid", { "text-anchor": "middle", fill: b.valid ? "#8fe39a" : "#bdbdbd" });
    series.forEach(([k, name, col], j) => {
      el("circle", { cx: cx + (j - 1) * 14, cy: y(b[k]), r: 5, fill: col, stroke: C.surface, "stroke-width": 2 }, svg);
    });
    const hit = el("rect", { x: cx - band / 2, y: T, width: band, height: H - B - T + 40, fill: "transparent" }, svg);
    hover(hit, `<b>VIS ${b.bin}</b> — ${b.valid ? "valid (blank rate < 5 %)" : "not valid"}<br>` +
      series.map(([k, n, , nk]) => `${n}: ${(b[k] * 100).toFixed(1)} % (n = ${b[nk]})`).join("<br>") +
      (b.purity != null ? `<br>Purity estimate: ${b.purity}` : ""));
  });
}

// ---- 3. Phase 2 DECam outcomes (bars, sorted) ----
function chartDecam(id, counts) {
  const rows = Object.entries(counts).sort((a, b) => b[1] - a[1]);
  const W = 760, rowH = 30, L = 270, R = 60, H = rows.length * rowH + 30;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 400, L, W - R);
  vgrid(svg, x, [0, 100, 200, 300, 400], 4, H - 26);
  rows.forEach(([lab, v], i) => {
    const yy = 6 + i * rowH;
    txt(svg, L - 10, yy + 16, lab, { "text-anchor": "end", class: "lbl" });
    const w = Math.max(2, x(v) - L);
    el("path", { d: roundedBar(L, yy + 5, w, 16), fill: C.c1 }, svg);
    txt(svg, L + w + 6, yy + 17, v, { class: "lbl" });
    hover(el("rect", { x: 0, y: yy, width: W, height: rowH, fill: "transparent" }, svg), `<b>${lab}</b>: ${v} of 402 targets`);
  });
  xAxis(svg, x, [0, 100, 200, 300, 400], H - 26);
}

// ---- 4. P1-574 illustrative orbit (top-down, ecliptic) ----
function chartOrbit(id, o) {
  const W = 760, H = 560;
  const svg = svgIn(id, W, H); if (!svg) return;
  // left: full view; right: zoom on the observed arc
  const s1 = 5.2, cx1 = 250, cy1 = 280;
  const P = (p) => [cx1 + p[0] * s1, cy1 - p[1] * s1];
  el("rect", { x: 10, y: 10, width: 480, height: 540, fill: "none", stroke: C.grid, rx: 8 }, svg);
  el("circle", { cx: cx1, cy: cy1, r: 30.07 * s1, fill: "none", stroke: C.axis, "stroke-dasharray": "3 4" }, svg);
  txt(svg, cx1, cy1 - 30.07 * s1 - 6, "Neptune orbit, 30.1 AU", { "text-anchor": "middle" });
  el("circle", { cx: cx1, cy: cy1, r: 4, fill: C.warn }, svg); txt(svg, cx1 + 8, cy1 + 4, "Sun");
  const d = o.orbit.map((p, i) => (i ? "L" : "M") + P(p).join(",")).join("");
  el("path", { d, fill: "none", stroke: C.c1, "stroke-width": 1.5, "stroke-dasharray": "5 4" }, svg);
  const arc = o.epochs.map((p, i) => (i ? "L" : "M") + P([p.x, p.y]).join(",")).join("");
  el("path", { d: arc, fill: "none", stroke: C.c2, "stroke-width": 4, "stroke-linecap": "round" }, svg);
  txt(svg, 22, 32, "Full orbit (two-body), ecliptic plane, top-down", { class: "lbl" });
  txt(svg, 22, 50, "x toward the vernal equinox; units AU");
  // zoom box
  const xs = o.epochs.map(p => p.x), ys = o.epochs.map(p => p.y);
  const zx0 = Math.min(...xs) - 1, zx1 = Math.max(...xs) + 1, zy0 = Math.min(...ys) - 1.5, zy1 = Math.max(...ys) + 1.5;
  const [bx0, by0] = P([zx0, zy1]), [bx1, by1] = P([zx1, zy0]);
  el("rect", { x: bx0, y: by0, width: bx1 - bx0, height: by1 - by0, fill: "none", stroke: C.ink2 }, svg);
  el("line", { x1: bx1, y1: by0, x2: 520, y2: 10, stroke: C.grid }, svg);
  el("line", { x1: bx1, y1: by1, x2: 520, y2: 550, stroke: C.grid }, svg);
  el("rect", { x: 520, y: 10, width: 230, height: 540, fill: "none", stroke: C.grid, rx: 8 }, svg);
  txt(svg, 532, 32, "Observed arc, 2003–2025", { class: "lbl" });
  const zs = Math.min(200 / (zx1 - zx0), 500 / (zy1 - zy0));
  const Z = (x, y) => [635 + (x - (zx0 + zx1) / 2) * zs, 290 - (y - (zy0 + zy1) / 2) * zs];
  const zd = o.orbit.filter(p => p[0] > zx0 - 3 && p[1] > zy0 - 3 && p[1] < zy1 + 3 && p[0] < zx1 + 3);
  const seg = (f) => o.arc.filter(f).map((p, i) => (i ? "L" : "M") + Z(p[1], p[2]).join(",")).join("");
  el("path", { d: seg(p => p[0] <= 2016.5), fill: "none", stroke: C.c2, "stroke-width": 2, "stroke-dasharray": "5 5" }, svg);
  el("path", { d: seg(p => p[0] >= 2016.5), fill: "none", stroke: C.c2, "stroke-width": 2 }, svg);
  const mid = o.arc.find(p => p[0] === 2010.0); const [mx, my] = Z(mid[1], mid[2]);
  txt(svg, mx + 12, my - 6, "2004 → 2016 link", { class: "lbl" });
  txt(svg, mx + 12, my + 10, "disputed (R-02)");
  const verdict = { "2003": "Held out by Codex; not supported by the review", "2004": "In Codex final orbit; review: insufficient evidence (p ≈ 0.08)",
    "2016": "DES: Codex in orbit; review support post hoc", "2017": "CFHT: supported by both analyses", "2018": "DES: Codex in orbit; review support post hoc",
    "2019": "Subaru: no constraint", "2020": "Subaru HSC: strong; held-out night predicted to 0.023″", "2023": "Euclid discovery epoch (+ DECam pilot)",
    "2024": "DECam: held out, weak", "2025": "DECam: no constraint (too shallow)" };
  o.epochs.forEach((p, i) => {
    const [x, y] = Z(p.x, p.y);
    el("circle", { cx: x, cy: y, r: 5, fill: C.c2, stroke: C.surface, "stroke-width": 2 }, svg);
    if (["2003", "2004", "2016", "2018", "2020", "2023", "2025"].includes(p.label)) txt(svg, x + 10, y + 4, p.label, { class: "lbl" });
    hover(el("circle", { cx: x, cy: y, r: 12, fill: "transparent" }, svg), `<b>${p.label}</b> · r = ${p.r} AU (model)<br>${verdict[p.label] || ""}`);
    const [fx, fy] = P([p.x, p.y]);
    hover(el("circle", { cx: fx, cy: fy, r: 8, fill: "transparent" }, svg), `<b>${p.label}</b> · r = ${p.r} AU (model)<br>${verdict[p.label] || ""}`);
  });
  txt(svg, 532, 536, `Period ≈ ${Math.round(o.period_yr)} yr; arc ≈ 8 % of one orbit`);
}

// ---- 5. Review controls: small multiples, each on its own axis ----
function chartDesA2(id, d) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 7, L, W - R);
  vgrid(svg, x, [0, 2, 4, 6], T, H - 40);
  const rows = [["Blank triples", "blank"], ["Wrong orbits", "wrong"], ["Claimed orbit", "true"]];
  rows.forEach(([lab, k], i) => {
    const y = T + 22 + i * 52;
    txt(svg, L - 8, y + 4, lab, { "text-anchor": "end", class: "lbl" });
    if (k === "blank") {
      el("line", { x1: x(0), x2: x(d.blank.q99), y1: y, y2: y, stroke: C.axis, "stroke-width": 6, "stroke-linecap": "round" }, svg);
      el("line", { x1: x(d.blank.median), x2: x(d.blank.median), y1: y - 8, y2: y + 8, stroke: C.ink2, "stroke-width": 2 }, svg);
      el("line", { x1: x(d.blank.q95), x2: x(d.blank.q95), y1: y - 6, y2: y + 6, stroke: C.ink2, "stroke-width": 2 }, svg);
      txt(svg, x(d.blank.q99) + 6, y + 4, "q99 " + d.blank.q99);
      hover(el("rect", { x: L, y: y - 14, width: W - L - R, height: 28, fill: "transparent" }, svg),
        `<b>${d.n_blank.toLocaleString()} blank triples</b><br>median ${d.blank.median}, q95 ${d.blank.q95}, q99 ${d.blank.q99}<br>p(blank ≥ claimed) = ${d.p}`);
    } else if (k === "wrong") {
      Object.entries(d.wrong).forEach(([n, v]) => {
        const c = el("circle", { cx: x(v), cy: y, r: 5, fill: C.c2, stroke: C.surface, "stroke-width": 2 }, svg);
        hover(el("circle", { cx: x(v), cy: y, r: 9, fill: "transparent" }, svg), `<b>Wrong orbit ${n}</b>: M = ${v}`);
      });
      txt(svg, x(Math.max(...Object.values(d.wrong))) + 10, y + 4, "4 shifted orbits");
    } else {
      el("circle", { cx: x(d.true), cy: y, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
      txt(svg, x(d.true) - 10, y + 4, "M = " + d.true, { "text-anchor": "end", class: "lbl" });
      hover(el("circle", { cx: x(d.true), cy: y, r: 10, fill: "transparent" }, svg), `<b>Claimed orbit</b>: M = ${d.true} at s = ${d.s}<br>Post hoc statistic`);
    }
  });
  xAxis(svg, x, [0, 2, 4, 6], H - 40, v => v, "M = min per-season S/N (2016/17/18)");
}
function chartSubaruHA2(id, d) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(-2, 22, L, W - R);
  vgrid(svg, x, [0, 5, 10, 15, 20], T, H - 40);
  // clean blanks as a jittered strip (deterministic jitter)
  const y1 = T + 22, y2 = T + 74, y3 = T + 126;
  txt(svg, L - 8, y1 + 4, `${d.clean.length + d.clean_nonfinite} clean blanks`, { "text-anchor": "end", class: "lbl" });
  d.clean.forEach((v, i) => el("circle", { cx: x(v), cy: y1 + ((i * 37) % 17) - 8, r: 2.5, fill: C.ink2, "fill-opacity": .7 }, svg));
  hover(el("rect", { x: L, y: y1 - 14, width: W - L - R, height: 28, fill: "transparent" }, svg),
    `<b>${d.clean.length + d.clean_nonfinite} clean blank windows</b><br>median M = ${d.clean_median}, max ${d.clean_max}<br>${d.clean_nonfinite} have M = −∞ in the archived file and are not drawn`);
  txt(svg, L - 8, y2 + 4, `19 excluded blanks`, { "text-anchor": "end", class: "lbl" });
  d.contaminated.forEach((c, i) => {
    el("circle", { cx: x(c.M), cy: y2 + ((i * 37) % 13) - 6, r: 3, fill: "none", stroke: C.c2, "stroke-width": 1.5 }, svg);
    hover(el("circle", { cx: x(c.M), cy: y2 + ((i * 37) % 13) - 6, r: 7, fill: "transparent" }, svg),
      `<b>Excluded blank</b>: M = ${c.M}<br>shift runs ${c.perp}″ from the scan line, so the window re-crosses the target (post-hoc 3″ cut)`);
  });
  txt(svg, L - 8, y3 + 4, "Claimed object", { "text-anchor": "end", class: "lbl" });
  el("circle", { cx: x(d.true), cy: y3, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
  txt(svg, x(d.true) - 10, y3 + 4, "M = " + d.true, { "text-anchor": "end", class: "lbl" });
  hover(el("circle", { cx: x(d.true), cy: y3, r: 10, fill: "transparent" }, svg), `<b>Subaru 2020, four nights</b>: M = ${d.true}<br>Post hoc H-A2; absolute S/N overstated (no variance plane)`);
  xAxis(svg, x, [0, 5, 10, 15, 20], H - 40, v => v, "M = min per-night S/N at a common position");
  txt(svg, L + 4, y1 + 26, `+ ${d.clean_nonfinite} with M = −∞, not drawn`);
}
function chartCfht(id, rows) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 35, L, W - R);
  vgrid(svg, x, [0, 10, 20, 30], T, H - 40);
  const verdict = { "2003": "peak 3–4″ off the prediction, near a static source: not supported", "2004": "p ≈ 0.08: insufficient evidence", "2017": "p ≈ 0.007: support" };
  rows.forEach((r, i) => {
    const y = T + 22 + i * 52;
    txt(svg, L - 8, y + 4, "CFHT " + r.year, { "text-anchor": "end", class: "lbl" });
    el("line", { x1: x(0), x2: x(r.blank_q95), y1: y, y2: y, stroke: C.axis, "stroke-width": 6, "stroke-linecap": "round" }, svg);
    el("line", { x1: x(r.blank_median), x2: x(r.blank_median), y1: y - 8, y2: y + 8, stroke: C.ink2, "stroke-width": 2 }, svg);
    el("circle", { cx: x(r.snr), cy: y, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
    txt(svg, x(r.snr) + 9, y - 8, r.snr, { class: "lbl" });
    hover(el("rect", { x: L, y: y - 16, width: W - L - R, height: 32, fill: "transparent" }, svg),
      `<b>CFHT ${r.year} stack</b>: S/N ${r.snr} (peak offset ${r.offset.join(", ")}″)<br>${r.n_blank} blanks: median ${r.blank_median}, q95 ${r.blank_q95}<br>p(blank ≥) = ${r.p} — ${verdict[r.year] || ""}`);
  });
  xAxis(svg, x, [0, 10, 20, 30], H - 40, v => v, "Stack peak S/N (bar: blanks to q95; tick: median)");
}

// ---- image lightbox ----
document.addEventListener("DOMContentLoaded", () => {
  const lb = document.createElement("div"); lb.className = "lightbox"; const li = document.createElement("img"); lb.appendChild(li); document.body.appendChild(lb);
  lb.addEventListener("click", () => lb.style.display = "none");
  document.querySelectorAll("figure img").forEach(img => img.addEventListener("click", () => { li.src = img.src; li.alt = img.alt; lb.style.display = "flex"; }));
});

async function loadViz() { const r = await fetch("data/viz.json"); return r.json(); }
