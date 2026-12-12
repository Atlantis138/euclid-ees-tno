// Candidate table (shared by the English and Chinese pages). Needs charts.js for tr(), ZH, ROOT.
"use strict";
(async () => {
  const DZ = { "outside test": "未纳入", "too faint": "太暗", "artefact": "假象", "no coverage": "无覆盖", "should be visible, not seen": "应可见但未见", "rediscovery (doubtful: gate failed)": "可能匹配（存疑）", "doubtful": "存疑" };
  const dz = v => ZH && v ? (DZ[v] || v) : v === "rediscovery (doubtful: gate failed)" ? "Possible match (doubtful)" : v;
  const labels = {
    yes: tr("Met · eligible", "达标 · 有效档"),
    no: tr("Below · eligible", "未达标 · 有效档"),
    "yes-out": tr("Met · excluded bin", "达标 · 该档不计"),
    "no-out": tr("Below · excluded bin", "未达标 · 该档不计")
  };
  const rows = await (await fetch(ROOT + "data/candidates.json?v=20261212c")).json();
  for (const r of rows) {
    if (r.nisp) r.nisp = (r.nisp === "support" ? "yes" : "no") + (r.nisp_bin_valid ? "" : "-out");
    if (r.status === "kept" && !r.decam) r.decam = "outside test";
  }
  const tb = document.querySelector("#ctable tbody");
  const fd = document.getElementById("fd");
  [...new Set(rows.map(r => r.decam).filter(Boolean))].sort().forEach(v => fd.add(new Option(dz(v), v)));
  let key = "name", dir = 1;
  const stat = { kept: `<span class="chip none" style="border-style:solid">${tr("kept", "保留")}</span>`, known: `<span class="chip good">${tr("known", "已知")}</span>`, rejected: `<span class="chip crit">${tr("rejected", "剔除")}</span>` };
  const f = (v, d = "") => v == null ? d : v;
  function render() {
    const n = document.getElementById("fn").value;
    const q = document.getElementById("q").value.trim().toLowerCase();
    const s = document.getElementById("fs").value, g = document.getElementById("fg").value, d = fd.value, dist = document.getElementById("fdist").checked;
    const out = rows.filter(r => (!q || r.name.toLowerCase().includes(q) || (r.known_as || "").toLowerCase().includes(q))
      && (!n || r.nisp === n) && (!s || r.status === s) && (!g || r.grade === g) && (!d || r.decam === d) && (!dist || r.d_single != null))
      .sort((a, b) => { const x = a[key], y = b[key]; if (x == null && y == null) return 0; if (x == null) return 1; if (y == null) return -1; return (x > y ? 1 : x < y ? -1 : 0) * dir; });
    document.getElementById("count").textContent = tr(`${out.length} of ${rows.length} tracks`, `${out.length} / ${rows.length} 条轨迹`);
    tb.innerHTML = out.map(r => `<tr>
      <td>${r.name === "P1-574" ? '<a href="p1574.html">P1-574</a>' : r.name}${r.known_as ? `<br><span class="small muted">${r.known_as}</span>` : ""}</td>
      <td>${stat[r.status] || r.status}</td><td>${f(r.vis_phase2)}</td>
      <td>${labels[r.nisp] || "—"}</td><td>${f(dz(r.decam), "—")}</td>
      <td>${f(r.rate)}</td><td>${f(r.pa)}</td>
      <td>${r.d_single != null ? `${r.d_single} <span class="small muted">(${f(r.d_single_lo, "?")}–${f(r.d_single_hi, "?")})</span>` : ""}</td>
      <td>${f(r.k_sig)}</td><td>${f(r.ra)}</td><td>${f(r.dec)}</td>
      <td>${f(r.tile)}</td><td>${f(r.grade, "—")}</td></tr>`).join("");
  }
  document.querySelectorAll("#ctable th").forEach(th => th.addEventListener("click", () => {
    const k = th.dataset.k; dir = key === k ? -dir : 1; key = k;
    document.querySelectorAll("#ctable th").forEach(t => t.textContent = t.textContent.replace(/ [▲▼]$/, ""));
    th.textContent += dir > 0 ? " ▲" : " ▼"; render();
  }));
  ["q", "fs", "fn", "fg", "fdist"].forEach(id => document.getElementById(id).addEventListener("input", render));
  fd.addEventListener("input", render);
  const params = new URLSearchParams(location.search);
  document.getElementById("q").value = params.get("q") || "";
  const view = params.get("view");
  if (["known", "rejected", "kept", "distance"].includes(view)) {
    document.getElementById("fs").value = view === "distance" ? "kept" : view;
    document.getElementById("fdist").checked = view === "distance";
  }
  if (params.has("decam")) fd.value = params.get("decam");
  if (params.has("nisp")) document.getElementById("fn").value = params.get("nisp");
  render();
})();
