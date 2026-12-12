// Candidate table (shared by the English and Chinese pages). Needs charts.js for tr(), ZH, ROOT.
"use strict";
(async () => {
  const DZ = { "too faint": "太暗", "artefact": "假象", "no coverage": "无覆盖", "should be visible, not seen": "应可见但未见", "rediscovery (doubtful: gate failed)": "可能匹配（存疑）", "doubtful": "存疑" };
  const dz = v => ZH && v ? (DZ[v] || v) : v === "rediscovery (doubtful: gate failed)" ? "Possible match (doubtful)" : v;
  const NZ = { "support": "支持", "no support": "不支持" };
  const rows = await (await fetch(ROOT + "data/candidates.json")).json();
  const tb = document.querySelector("#ctable tbody");
  const fd = document.getElementById("fd");
  [...new Set(rows.map(r => r.decam).filter(Boolean))].sort().forEach(v => fd.add(new Option(dz(v), v)));
  let key = "name", dir = 1;
  const stat = { kept: `<span class="chip none" style="border-style:solid">${tr("kept", "保留")}</span>`, known: `<span class="chip good">${tr("known", "已知")}</span>`, rejected: `<span class="chip crit">${tr("rejected", "剔除")}</span>` };
  const f = (v, d = "") => v == null ? d : v;
  function render() {
    const q = document.getElementById("q").value.trim().toLowerCase();
    const s = document.getElementById("fs").value, g = document.getElementById("fg").value, d = fd.value, dist = document.getElementById("fdist").checked;
    const out = rows.filter(r => (!q || r.name.toLowerCase().includes(q) || (r.known_as || "").toLowerCase().includes(q))
      && (!s || r.status === s) && (!g || r.grade === g) && (!d || r.decam === d) && (!dist || r.d_single != null))
      .sort((a, b) => { const x = a[key], y = b[key]; if (x == null && y == null) return 0; if (x == null) return 1; if (y == null) return -1; return (x > y ? 1 : x < y ? -1 : 0) * dir; });
    document.getElementById("count").textContent = tr(`${out.length} of ${rows.length} tracks`, `${out.length} / ${rows.length} 条轨迹`);
    tb.innerHTML = out.map(r => `<tr${r.name === "P1-574" ? ' class="hl"' : ""}>
      <td>${r.name === "P1-574" ? '<a href="p1574.html">P1-574</a>' : r.name}${r.known_as ? `<br><span class="small muted">${r.known_as}</span>` : ""}</td>
      <td>${stat[r.status] || r.status}</td><td>${f(r.vis)}</td><td>${f(r.rate)}</td><td>${f(r.pa)}</td>
      <td>${r.d_single != null ? `${r.d_single} <span class="small muted">(${f(r.d_single_lo, "?")}–${f(r.d_single_hi, "?")})</span>` : ""}</td>
      <td>${f(r.k_sig)}</td><td>${f(r.grade)}</td>
      <td>${r.nisp ? (ZH ? NZ[r.nisp] : r.nisp) + (r.nisp_bin_valid ? "" : ` <span class="small muted">${tr("(bin not valid)", "（该档不计入）")}</span>`) : ""}</td>
      <td>${f(dz(r.decam))}</td><td>${f(r.ra)}</td><td>${f(r.dec)}</td><td>${f(r.tile)}</td></tr>`).join("");
  }
  document.querySelectorAll("#ctable th").forEach(th => th.addEventListener("click", () => {
    const k = th.dataset.k; dir = key === k ? -dir : 1; key = k;
    document.querySelectorAll("#ctable th").forEach(t => t.textContent = t.textContent.replace(/ [▲▼]$/, ""));
    th.textContent += dir > 0 ? " ▲" : " ▼"; render();
  }));
  ["q", "fs", "fg", "fdist"].forEach(id => document.getElementById(id).addEventListener("input", render));
  fd.addEventListener("input", render);
  const hash = new URLSearchParams(location.search).get("q"); if (hash) document.getElementById("q").value = hash;
  render();
})();
