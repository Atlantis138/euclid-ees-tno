// First-epoch equatorial coordinates from the catalogue. East is left.
"use strict";
(async () => {
  const host = document.querySelector("#sky-map");
  const link = document.querySelector("#sky-link");
  const info = document.querySelector("#sky-info");
  const buttons = [...document.querySelectorAll("[data-view]")];
  const response = await fetch(ROOT + "data/candidates.json?v=20261212c");
  if (!response.ok) throw new Error(response.status);
  const rows = await response.json();
  const color = { known: "#ffb567", kept: "#70b9ff", rejected: "#aaa" };
  const svg = el("svg", { viewBox: "0 0 840 530", role: "img",
    "aria-label": tr("Survey tracks by right ascension and declination", "轨迹的赤经与赤纬分布") }, host);
  const x = ra => 812 - (ra - 5.8) * 96, y = dec => 490 - (dec - 1.7) * 96;
  for (let i = 6; i <= 13; i++) {
    el("line", {x1:x(i), x2:x(i), y1:10, y2:490, stroke:C.grid}, svg);
    txt(svg, x(i), 519, i + "°", {"text-anchor":"middle"});
  }
  for (let i = 2; i <= 6; i++) {
    el("line", {x1:46, x2:812, y1:y(i), y2:y(i), stroke:C.grid}, svg);
    txt(svg, 37, y(i)+6, i + "°", {"text-anchor":"end"});
  }
  const points = el("g", {}, svg);
  const ring = el("circle", {r:11, stroke:"white", fill:"none", "stroke-width":2, visibility:"hidden"}, svg);
  const subsets = {
    all: rows, kept: rows.filter(r => r.status === "kept"),
    known: rows.filter(r => r.status === "known"), rejected: rows.filter(r => r.status === "rejected")
  };
  subsets.distance = subsets.kept.filter(r => r.d_single != null);
  let visible;
  function show(view) {
    visible = subsets[view];
    buttons.forEach(b => b.setAttribute("aria-pressed", b.dataset.view === view));
    points.replaceChildren();
    ring.setAttribute("visibility", "hidden");
    info.textContent = "";
    for (const r of visible) {
      const cx = x(r.ra), cy = y(r.dec);
      if (r.status === "rejected") {
        el("path", {d:'M'+(cx-4)+' '+(cy-4)+'l8 8m0 -8l-8 8', stroke:color.rejected, "stroke-width":2}, points);
      } else {
        el("circle", {cx, cy, r:r.status === "known" ? 6 : 3.5, fill:color[r.status], stroke:"#0c141f"}, points);
      }
    }
    link.href = "candidates.html" + (view === "all" ? "" : "?view=" + view);
    link.textContent = tr("View " + visible.length + " tracks →", "在总表查看这 " + visible.length + " 条轨迹 →");
  }
  buttons.forEach(b => {
    const view = b.dataset.view;
    b.append(" " + subsets[view].length);
    b.addEventListener("click", () => show(view));
  });
  svg.addEventListener("click", event => {
    const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    let best = 14 * 840 / svg.clientWidth, match;
    for (const r of visible) {
      const d = Math.hypot(x(r.ra)-p.x, y(r.dec)-p.y);
      if (d < best) { best = d; match = r; }
    }
    if (!match) return;
    ring.setAttribute("cx", x(match.ra));
    ring.setAttribute("cy", y(match.dec));
    ring.setAttribute("visibility", "visible");
    const a = document.createElement("a");
    a.href = "candidates.html?q=" + encodeURIComponent(match.name);
    a.textContent = match.name;
    info.replaceChildren(a, (match.known_as ? " · " + match.known_as : "") + " · VIS " + match.vis_phase2);
  });
  show("all");
})().catch(() => {
  document.querySelector("#sky-info").textContent = tr("Map unavailable. Open the catalogue.", "天区图加载失败，请查看总表。");
});
