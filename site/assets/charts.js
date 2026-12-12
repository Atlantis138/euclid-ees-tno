// Interactive SVG charts for the project site. No dependencies.
// Data: site/data/viz.json (built by tools/build_site_data.py from archived results and the adopted orbit).
"use strict";
const C = { c1: "#338ced", c2: "#e76624", c3: "#00a888", ink: "#efefef", ink2: "#9c9c9c", grid: "#303030", axis: "#474747", surface: "#191919",
  good: "#0aac23", warn: "#fbb315", crit: "#dc3c3d", none: "#8a8a8a" };
const NS = "http://www.w3.org/2000/svg";
// Language: pages under site/zh/ set <html lang="zh-CN"> and window.SITE_ROOT = "../".
const ZH = (document.documentElement.lang || "").startsWith("zh");
const tr = (en, zh) => ZH ? zh : en;
const ROOT = window.SITE_ROOT || "";
// Remember the reader's language choice and follow it on later visits.
(function () {
  try {
    const pref = localStorage.getItem("site-lang");
    if (pref && pref !== (ZH ? "zh" : "en") && !sessionStorage.getItem("lang-redirected")) {
      sessionStorage.setItem("lang-redirected", "1");
      const alt = document.querySelector('link[rel="alternate"][hreflang]');
      if (alt) location.replace(alt.href);
    }
  } catch (e) {}
  document.addEventListener("click", e => {
    const a = e.target.closest("a[data-lang]");
    if (a) try { localStorage.setItem("site-lang", a.dataset.lang); sessionStorage.removeItem("lang-redirected"); } catch (err) {}
  });
})();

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
    [tr("Linked tracks", "关联轨迹"), 633, tr("All tracks linked over 16.01 deg² of EES VIS stacks", "在 16.01 平方度 EES VIS 叠加图上关联出的全部轨迹")],
    [tr("Unidentified tracks", "未识别轨迹"), 612, tr("Not matched to any known object (21 known TNOs were recovered)", "与任何已知天体都不匹配（另找回 21 个已知 TNO）")],
    [tr("Kept after visual vetting", "目视审核后保留"), 565, tr("Passed frozen vetting rules 1–4; 47 rejected", "通过冻结的审核规则 1–4；剔除 47 条")],
    [tr("Single-exposure distance fit", "单次曝光距离拟合"), 177, tr("Kept candidates with a single-exposure fit; method validated on 21 known TNOs (p = 0.64)", "有单次曝光拟合的保留候选；方法用 21 个已知 TNO 验证（p = 0.64）")],
    [tr("Distance with ≥ 3σ curvature", "弯曲 ≥ 3σ 的距离"), 86, tr("24–59 AU (±25 %); biased low by selection", "24–59 AU（±25%）；因选择效应偏低")],
    [tr("Grade B (NISP support in a valid bin)", "B 级（有效档内有 NISP 支持）"), 195, tr("NISP support in a bin where the test is valid (population-level evidence)", "在检验有效的亮度档内有 NISP 支持（群体层面的证据）")],
    [tr("Grade A (requires reliable DECam recovery)", "A 级（需可靠的 DECam 检出）"), 0, tr("DECam recovered only 2 of 6 known objects, so no candidate received grade A", "DECam 仅找回 6 个已知天体中的 2 个，因此没有 A 级候选体")],
  ];
  const W = 760, rowH = 34, L = ZH ? 230 : 280, R = 60, H = rows.length * rowH + 30;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 650, L, W - R);
  vgrid(svg, x, [0, 200, 400, 600], 4, H - 26);
  rows.forEach(([lab, v, note], i) => {
    const y = 6 + i * rowH;
    txt(svg, L - 10, y + 17, lab, { "text-anchor": "end", class: "lbl" });
    const w = Math.max(0, x(v) - L);
    const bar = el("path", { d: roundedBar(L, y + 6, w, 16), fill: i >= 5 ? C.c3 : i >= 3 ? C.c2 : C.c1 }, svg);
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
  txt(svg, 14, (T + H - B) / 2, tr("NISP detection rate", "NISP 检出率"), { transform: `rotate(-90 14 ${(T + H - B) / 2})`, "text-anchor": "middle" });
  el("line", { x1: L, x2: W - R, y1: y(0.05), y2: y(0.05), stroke: C.ink2, "stroke-dasharray": "4 4" }, svg);
  txt(svg, L + 4, y(0.05) - 5, tr("5 % blank limit", "空白率 5% 上限"));
  const series = [["p_obs", tr("Candidates", "候选"), C.c1, "n_real"], ["p_r", tr("Injections", "注入假源"), C.c3, "n_inj"], ["p_b", tr("Blank positions", "空白位置"), C.c2, "n_blank"]];
  bins.forEach((b, i) => {
    const cx = L + band * (i + .5);
    txt(svg, cx, H - B + 18, b.bin, { "text-anchor": "middle", class: "lbl" });
    txt(svg, cx, H - B + 34, b.valid ? tr("✓ valid bin", "✓ 有效档") : tr("✕ not valid", "✕ 不计入"), { "text-anchor": "middle", fill: b.valid ? "#8fe39a" : "#bdbdbd" });
    series.forEach(([k, name, col], j) => {
      el("circle", { cx: cx + (j - 1) * 14, cy: y(b[k]), r: 5, fill: col, stroke: C.surface, "stroke-width": 2 }, svg);
    });
    const hit = el("rect", { x: cx - band / 2, y: T, width: band, height: H - B - T + 40, fill: "transparent" }, svg);
    hover(hit, `<b>VIS ${b.bin}</b> — ${b.valid ? tr("valid (blank rate < 5 %)", "有效（空白率 < 5%）") : tr("not valid", "不计入")}<br>` +
      series.map(([k, n, , nk]) => `${n}: ${(b[k] * 100).toFixed(1)} % (n = ${b[nk]})`).join("<br>") +
      (b.purity != null ? `<br>${tr("Purity estimate", "纯度估计")}: ${b.purity}` : ""));
  });
}

// ---- 3. Phase 2 DECam outcomes (bars, sorted) ----
function chartDecam(id, counts) {
  const zh = { "too faint": "太暗", "artefact": "假象", "no coverage": "无覆盖", "should be visible, not seen": "应可见但未见",
    "rediscovery (doubtful: gate failed)": "可能匹配（存疑）", "doubtful": "存疑" };
  const rows = Object.entries(counts).sort((a, b) => b[1] - a[1]).map(([k, v]) => [ZH ? (zh[k] || k) : k === "rediscovery (doubtful: gate failed)" ? "Possible match (doubtful)" : k, v]);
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
    hover(el("rect", { x: 0, y: yy, width: W, height: rowH, fill: "transparent" }, svg), `<b>${lab}</b>: ${v} ${tr("of 402 candidates", "/ 402 条候选")}`);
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
  txt(svg, cx1, cy1 - 30.07 * s1 - 6, tr("Neptune orbit, 30.1 AU", "海王星轨道，30.1 AU"), { "text-anchor": "middle" });
  el("circle", { cx: cx1, cy: cy1, r: 4, fill: C.warn }, svg); txt(svg, cx1 + 8, cy1 + 4, tr("Sun", "太阳"));
  const d = o.orbit.map((p, i) => (i ? "L" : "M") + P(p).join(",")).join("");
  el("path", { d, fill: "none", stroke: C.c1, "stroke-width": 1.5, "stroke-dasharray": "5 4" }, svg);
  const arc = o.epochs.filter(p => +p.label >= 2016 && +p.label <= 2023).map((p, i) => (i ? "L" : "M") + P([p.x, p.y]).join(",")).join("");
  el("path", { d: arc, fill: "none", stroke: C.c2, "stroke-width": 4, "stroke-linecap": "round" }, svg);
  txt(svg, 22, 32, tr("Full orbit (two-body), ecliptic plane, top-down", "完整轨道（二体），黄道面俯视"), { class: "lbl" });
  txt(svg, 22, 50, tr("x toward the vernal equinox; units AU", "x 轴指向春分点；单位 AU"));
  // zoom box
  const xs = o.epochs.map(p => p.x), ys = o.epochs.map(p => p.y);
  const zx0 = Math.min(...xs) - 1, zx1 = Math.max(...xs) + 1, zy0 = Math.min(...ys) - 1.5, zy1 = Math.max(...ys) + 1.5;
  const [bx0, by0] = P([zx0, zy1]), [bx1, by1] = P([zx1, zy0]);
  el("rect", { x: bx0, y: by0, width: bx1 - bx0, height: by1 - by0, fill: "none", stroke: C.ink2 }, svg);
  el("line", { x1: bx1, y1: by0, x2: 520, y2: 10, stroke: C.grid }, svg);
  el("line", { x1: bx1, y1: by1, x2: 520, y2: 550, stroke: C.grid }, svg);
  el("rect", { x: 520, y: 10, width: 230, height: 540, fill: "none", stroke: C.grid, rx: 8 }, svg);
  txt(svg, 532, 32, tr("Archival seasons, 2003–2025", "存档观测季，2003–2025"), { class: "lbl" });
  const zs = Math.min(200 / (zx1 - zx0), 500 / (zy1 - zy0));
  const Z = (x, y) => [635 + (x - (zx0 + zx1) / 2) * zs, 290 - (y - (zy0 + zy1) / 2) * zs];
  const seg = (f) => o.arc.filter(f).map((p, i) => (i ? "L" : "M") + Z(p[1], p[2]).join(",")).join("");
  el("path", { d: seg(p => p[0] <= 2016.5), fill: "none", stroke: C.c2, "stroke-width": 2, "stroke-dasharray": "5 5" }, svg);
  el("path", { d: seg(p => p[0] >= 2016.5 && p[0] <= 2024), fill: "none", stroke: C.c2, "stroke-width": 2 }, svg);
  el("path", { d: seg(p => p[0] >= 2024), fill: "none", stroke: C.c2, "stroke-width": 2, "stroke-dasharray": "5 5" }, svg);
  const verdict = ZH ? { "2003": "Codex 留作检验；复核不支持", "2004": "在 Codex 的扩展拟合中；复核：证据不足（p ≈ 0.08）；未纳入采用的轨道",
    "2006": "CFHT 单张图像有异常像素", "2010": "CFHT 单夜信号，未用于 B",
    "2016": "DES：用于采用的轨道；复核：事后统计支持", "2017": "CFHT 两项分析均检出，未用于 B", "2018": "DES：用于采用的轨道；复核：事后统计支持",
    "2019": "Subaru 11 月 H200024 的五个位置已用于 B", "2020": "Subaru HSC：三夜联合 S/N 27.8；冻结轨道对留出一夜的预报误差 0.023″", "2023": "Euclid 发现历元",
    "2024": "DECam：留作检验，信号弱", "2025": "DECam：无约束（深度不足）" } :
    { "2003": "Held out by Codex; not supported by the review", "2004": "In Codex's extended fit; review: insufficient evidence (p ≈ 0.08); not in the adopted orbit",
    "2006": "CFHT single frame with a pixel spike", "2010": "CFHT single night, excluded from B",
    "2016": "DES: in the adopted orbit; review: support (post hoc)", "2017": "CFHT detected in both analyses, excluded from B", "2018": "DES: in the adopted orbit; review: support (post hoc)",
    "2019": "Subaru H200024, five November positions used in B", "2020": "Subaru HSC: joint S/N 27.8 over three nights; frozen orbit predicted the held-out night to 0.023″", "2023": "Euclid discovery epoch",
    "2024": "DECam: held out, weak signal", "2025": "DECam: no constraint (too shallow)" };
  o.epochs.forEach((p, i) => {
    const [x, y] = Z(p.x, p.y);
    el("circle", { cx: x, cy: y, r: 5, fill: ["2016","2018","2019","2020","2023"].includes(p.label) ? C.c2 : C.surface, stroke: C.c2, "stroke-width": 1.5 }, svg);
    const left = ["2017", "2024"].includes(p.label);
    txt(svg, x + (left ? -10 : 10), y + 4, p.label, { class: "lbl", "text-anchor": left ? "end" : "start" });
    hover(el("circle", { cx: x, cy: y, r: 12, fill: "transparent" }, svg), `<b>${p.label}</b> · r = ${p.r} AU (${tr("model", "模型")})<br>${verdict[p.label] || ""}`);
    const [fx, fy] = P([p.x, p.y]);
    hover(el("circle", { cx: fx, cy: fy, r: 8, fill: "transparent" }, svg), `<b>${p.label}</b> · r = ${p.r} AU (${tr("model", "模型")})<br>${verdict[p.label] || ""}`);
  });
  txt(svg, 532, 536, tr(`Period ≈ ${Math.round(o.period_yr)} yr; 2016–2023 ≈ 2.6 % of it`, `周期约 ${Math.round(o.period_yr)} 年；2016–2023 约占 2.6%`));
}

// ---- 5. Review controls: small multiples, each on its own axis ----
function chartDesA2(id, d) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 7, L, W - R);
  vgrid(svg, x, [0, 2, 4, 6], T, H - 40);
  const rows = [[tr("Blank triples", "空白三元组"), "blank"], [tr("Wrong orbits", "错误轨道"), "wrong"], [tr("P1-574 orbit", "P1-574 轨道"), "true"]];
  rows.forEach(([lab, k], i) => {
    const y = T + 22 + i * 52;
    txt(svg, L - 8, y + 4, lab, { "text-anchor": "end", class: "lbl" });
    if (k === "blank") {
      el("line", { x1: x(0), x2: x(d.blank.q99), y1: y, y2: y, stroke: C.axis, "stroke-width": 6, "stroke-linecap": "round" }, svg);
      el("line", { x1: x(d.blank.median), x2: x(d.blank.median), y1: y - 8, y2: y + 8, stroke: C.ink2, "stroke-width": 2 }, svg);
      el("line", { x1: x(d.blank.q95), x2: x(d.blank.q95), y1: y - 6, y2: y + 6, stroke: C.ink2, "stroke-width": 2 }, svg);
      txt(svg, x(d.blank.q99) + 6, y + 4, "q99 " + d.blank.q99);
      hover(el("rect", { x: L, y: y - 14, width: W - L - R, height: 28, fill: "transparent" }, svg),
        `<b>${d.n_blank.toLocaleString()} ${tr("blank triples", "个空白三元组")}</b><br>${tr("median", "中位数")} ${d.blank.median}, q95 ${d.blank.q95}, q99 ${d.blank.q99}<br>p(${tr("blank ≥ P1-574", "空白 ≥ P1-574")}) = ${d.p}`);
    } else if (k === "wrong") {
      Object.entries(d.wrong).forEach(([n, v]) => {
        const c = el("circle", { cx: x(v), cy: y, r: 5, fill: C.c2, stroke: C.surface, "stroke-width": 2 }, svg);
        hover(el("circle", { cx: x(v), cy: y, r: 9, fill: "transparent" }, svg), `<b>${tr("Wrong orbit", "错误轨道")} ${n}</b>: M = ${v}`);
      });
      txt(svg, x(Math.max(...Object.values(d.wrong))) + 10, y + 4, tr("4 shifted orbits", "4 条平移轨道"));
    } else {
      el("circle", { cx: x(d.true), cy: y, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
      txt(svg, x(d.true) - 10, y + 4, "M = " + d.true, { "text-anchor": "end", class: "lbl" });
      hover(el("circle", { cx: x(d.true), cy: y, r: 10, fill: "transparent" }, svg), `<b>${tr("P1-574 orbit", "P1-574 轨道")}</b>: M = ${d.true}, s = ${d.s}<br>${tr("Post hoc statistic", "事后统计量")}`);
    }
  });
  xAxis(svg, x, [0, 2, 4, 6], H - 40, v => v, tr("M = min per-season S/N (2016/17/18)", "M = 各季（2016/17/18）S/N 的最小值"));
}
function chartSubaruHA2(id, d) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(-2, 22, L, W - R);
  vgrid(svg, x, [0, 5, 10, 15, 20], T, H - 40);
  // clean blanks as a jittered strip (deterministic jitter)
  const y1 = T + 22, y2 = T + 74, y3 = T + 126;
  txt(svg, L - 8, y1 + 4, tr(`${d.clean.length + d.clean_nonfinite} clean blanks`, `${d.clean.length + d.clean_nonfinite} 个干净空白`), { "text-anchor": "end", class: "lbl" });
  d.clean.forEach((v, i) => el("circle", { cx: x(v), cy: y1 + ((i * 37) % 17) - 8, r: 2.5, fill: C.ink2, "fill-opacity": .7 }, svg));
  hover(el("rect", { x: L, y: y1 - 14, width: W - L - R, height: 28, fill: "transparent" }, svg),
    tr(`<b>${d.clean.length + d.clean_nonfinite} clean blank windows</b><br>median M = ${d.clean_median}, max ${d.clean_max}<br>${d.clean_nonfinite} have M = −∞ in the archived file and are not drawn`, `<b>${d.clean.length + d.clean_nonfinite} 个干净空白窗口</b><br>M 中位数 ${d.clean_median}，最大 ${d.clean_max}<br>其中 ${d.clean_nonfinite} 个在存档文件中为 M = −∞，未画出`));
  txt(svg, L - 8, y2 + 4, tr(`19 excluded blanks`, `19 个被排除的空白`), { "text-anchor": "end", class: "lbl" });
  d.contaminated.forEach((c, i) => {
    el("circle", { cx: x(c.M), cy: y2 + ((i * 37) % 13) - 6, r: 3, fill: "none", stroke: C.c2, "stroke-width": 1.5 }, svg);
    hover(el("circle", { cx: x(c.M), cy: y2 + ((i * 37) % 13) - 6, r: 7, fill: "transparent" }, svg),
      tr(`<b>Excluded blank</b>: M = ${c.M}<br>shift runs ${c.perp}″ from the scan line, so the window re-crosses the target (post-hoc 3″ cut)`, `<b>被排除的空白</b>: M = ${c.M}<br>平移方向离扫描线仅 ${c.perp}″，窗口会再次扫过目标（事后定的 3″ 阈值）`));
  });
  txt(svg, L - 8, y3 + 4, tr("P1-574", "P1-574"), { "text-anchor": "end", class: "lbl" });
  el("circle", { cx: x(d.true), cy: y3, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
  txt(svg, x(d.true) - 10, y3 + 4, "M = " + d.true, { "text-anchor": "end", class: "lbl" });
  hover(el("circle", { cx: x(d.true), cy: y3, r: 10, fill: "transparent" }, svg), tr(`<b>Subaru 2020, four nights</b>: M = ${d.true}<br>Post hoc H-A2; absolute S/N overstated (no variance plane)`, `<b>Subaru 2020 四夜</b>: M = ${d.true}<br>事后统计 H-A2；绝对 S/N 偏高（缓存无方差平面）`));
  xAxis(svg, x, [0, 5, 10, 15, 20], H - 40, v => v, tr("M = min per-night S/N at a common position", "M = 同一位置上各夜 S/N 的最小值"));
  txt(svg, L + 4, y1 + 26, tr(`+ ${d.clean_nonfinite} with M = −∞, not drawn`, `另 ${d.clean_nonfinite} 个 M = −∞，未画出`));
}
function chartCfht(id, rows) {
  const W = 360, H = 230, L = 96, R = 20, T = 18;
  const svg = svgIn(id, W, H); if (!svg) return;
  const x = scale(0, 35, L, W - R);
  vgrid(svg, x, [0, 10, 20, 30], T, H - 40);
  const verdict = ZH ? { "2003": "峰值偏离预报 3–4″，靠近静止源：不支持", "2004": "p ≈ 0.08：证据不足", "2017": "p ≈ 0.007：支持" }
    : { "2003": "peak 3–4″ off the prediction, near a static source: not supported", "2004": "p ≈ 0.08: insufficient evidence", "2017": "p ≈ 0.007: support" };
  rows.forEach((r, i) => {
    const y = T + 22 + i * 52;
    txt(svg, L - 8, y + 4, "CFHT " + r.year, { "text-anchor": "end", class: "lbl" });
    el("line", { x1: x(0), x2: x(r.blank_q95), y1: y, y2: y, stroke: C.axis, "stroke-width": 6, "stroke-linecap": "round" }, svg);
    el("line", { x1: x(r.blank_median), x2: x(r.blank_median), y1: y - 8, y2: y + 8, stroke: C.ink2, "stroke-width": 2 }, svg);
    el("circle", { cx: x(r.snr), cy: y, r: 6, fill: C.c1, stroke: C.surface, "stroke-width": 2 }, svg);
    txt(svg, x(r.snr) + 9, y - 8, r.snr, { class: "lbl" });
    hover(el("rect", { x: L, y: y - 16, width: W - L - R, height: 32, fill: "transparent" }, svg),
      `<b>CFHT ${r.year} ${tr("stack", "叠加")}</b>: S/N ${r.snr} (${tr("peak offset", "峰值偏移")} ${r.offset.join(", ")}″)<br>${r.n_blank} ${tr("blanks", "个空白")}: ${tr("median", "中位数")} ${r.blank_median}, q95 ${r.blank_q95}<br>p(${tr("blank ≥", "空白 ≥")}) = ${r.p} — ${verdict[r.year] || ""}`);
  });
  xAxis(svg, x, [0, 10, 20, 30], H - 40, v => v, tr("Stack peak S/N (bar: blanks to q95; tick: median)", "叠加峰值 S/N（灰条：空白至 q95；竖线：中位数）"));
}

// ---- Euclid blink viewer (P1-574 discovery stamps) ----
function euclidBlink(id, m) {
  const host = document.getElementById(id); if (!host) return;
  host.innerHTML = "";
  const box = document.createElement("div"); box.className = "blink";
  const imgs = m.epochs.map(e => { const im = document.createElement("img"); im.src = ROOT + e.img; im.alt = `P1-574, Euclid VIS obs ${e.obs}`; box.appendChild(im); return im; });
  const S = m.stamp_px;
  const sv = el("svg", { viewBox: `0 0 ${S} ${S}` }, null);
  m.epochs.forEach(e => el("circle", { cx: e.px + .5, cy: S - 1 - e.py + .5, r: .9, fill: C.c2, opacity: .9 }, sv));
  const ring = el("circle", { r: 6, fill: "none", stroke: C.c2, "stroke-width": 1 }, sv);
  const cg = el("g", { transform: `translate(${S - 12},12)` }, sv);
  for (const [k, v] of Object.entries(m.compass)) {
    el("line", { x1: 0, y1: 0, x2: v[0] * 8, y2: v[1] * 8, stroke: "#333", "stroke-width": .7 }, cg);
    const t = el("text", { x: v[0] * 11, y: v[1] * 11 + 2, "text-anchor": "middle", style: "font-size:4.5px;fill:#333" }, cg); t.textContent = k;
  }
  el("line", { x1: 6, x2: 26, y1: S - 6, y2: S - 6, stroke: "#333", "stroke-width": .8 }, sv);
  const sb = el("text", { x: 16, y: S - 9, "text-anchor": "middle", style: "font-size:4.5px;fill:#333" }, sv); sb.textContent = '2″';
  box.appendChild(sv);
  const lab = document.createElement("div"); lab.className = "blinklab";
  const ctl = document.createElement("button"); ctl.className = "blinkbtn";
  host.appendChild(box); host.appendChild(lab); host.appendChild(ctl);
  const strip = document.createElement("div"); strip.className = "blinkstrip"; host.appendChild(strip);
  const t0 = m.epochs[0].jd;
  let k = 0, playing = true;
  const thumbs = m.epochs.map((e, i) => { const im = document.createElement("img"); im.src = ROOT + e.img; im.alt = ""; im.title = `obs ${e.obs}`; im.addEventListener("click", () => { k = i; playing = false; sync(); show(); }); strip.appendChild(im); return im; });
  function show() {
    imgs.forEach((im, i) => im.style.opacity = i === k ? 1 : 0);
    thumbs.forEach((im, i) => im.classList.toggle("on", i === k));
    const e = m.epochs[k];
    ring.setAttribute("cx", e.px + .5); ring.setAttribute("cy", S - 1 - e.py + .5);
    lab.textContent = tr(`Epoch ${k + 1}/${m.epochs.length} · obs ${e.obs} · +${((e.jd - t0) * 24).toFixed(1)} h · VIS ${e.mag.toFixed(2)}`,
      `历元 ${k + 1}/${m.epochs.length} · 观测 ${e.obs} · +${((e.jd - t0) * 24).toFixed(1)} 小时 · VIS ${e.mag.toFixed(2)}`);
  }
  function sync() { ctl.textContent = playing ? tr("Pause", "暂停") : tr("Play", "播放"); }
  ctl.addEventListener("click", () => { playing = !playing; sync(); });
  sync(); show();
  setInterval(() => { if (playing) { k = (k + 1) % imgs.length; show(); } }, 700);
}

// ---- image lightbox ----
document.addEventListener("DOMContentLoaded", () => {
  const lb = document.createElement("div"); lb.className = "lightbox"; const li = document.createElement("img"); lb.appendChild(li); document.body.appendChild(lb);
  lb.addEventListener("click", () => lb.style.display = "none");
  document.querySelectorAll("figure img").forEach(img => img.addEventListener("click", () => { li.src = img.src; li.alt = img.alt; lb.style.display = "flex"; }));
});

async function loadViz() { const r = await fetch(ROOT + "data/viz.json?v=20261212b"); return r.json(); }
async function loadStamps() { const r = await fetch(ROOT + "data/p1574_euclid.json"); return r.json(); }
