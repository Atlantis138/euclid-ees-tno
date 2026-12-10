"""PHASE2_PLAN C: one grade per kept candidate, from the DECam check (26_decam.py) and the NISP remeasure (27_nisp.py).

  A = DECam rediscovery (only if the A6 method gate passed; it did not, D16, so no A is given)
  B = NISP support (>= 2 bands S/N >= 4) in a VIS bin where the blank rate p_b < 5%
  C = Euclid only
The DECam verdict is kept as its own column. P1-195 is a DECam artefact (D16) and counts as "not seen".

usage: python3 28_phase2.py
Output: data/phase2.json
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import load, log, save  # noqa: E402

ARTEFACT = {"P1-195": "CCD 边缘坏列（D16）"}


def main():
    pg = {t["name"]: t for t in load("page1.json")["tracks"]}
    dc = load("decam_phase2.json")
    ns = load("nisp_phase2.json")
    gate = dc["gate"]["passed"]
    drow = {r["name"]: r for r in dc["rows"]}
    out = {}
    for n, t in pg.items():
        if t["st"] != "kept":
            continue
        d = drow.get(n)
        dv = d["verdict"] if d else None
        if n in ARTEFACT:
            dv = "假象"
        nv = ns["tracks"].get(n)
        grade = "C"
        if dv == "再发现" and gate:
            grade = "A"
        elif nv and nv["support"] and nv["bin_valid"]:
            grade = "B"
        rec = dict(grade=grade, decam=dv, nisp_support=nv["support"] if nv else None,
                   nisp_bin_valid=nv["bin_valid"] if nv else None, nisp_snr=nv["snr"] if nv else None)
        if d and d.get("snr") and dv in ("再发现", "存疑"):
            rec["decam_detail"] = dict(snr=d["snr"], delta=d["delta"], delta_err=d["delta_err"], fap=d["fap"],
                                       r_mag=d["r_mag"], pilot=d["pilot"])
        if n in ARTEFACT:
            rec["decam_note"] = ARTEFACT[n]
        out[n] = rec
    from collections import Counter
    cnt = Counter(r["grade"] for r in out.values())
    dcnt = Counter(r["decam"] for r in out.values() if r["decam"])
    save("phase2.json", dict(
        note="Phase-2 grades (PHASE2_PLAN C). All candidates remain unconfirmed. A needs a passed DECam method gate "
             "(it failed, D16), so no candidate is graded A; DECam rediscoveries are listed in the decam column.",
        decam_gate=dc["gate"], nisp_bins=ns["bins"], counts=dict(cnt), decam_counts=dict(dcnt), tracks=out))
    log("grades", dict(cnt), "decam", dict(dcnt))
    for n, r in out.items():
        if r["decam"] in ("再发现", "存疑"):
            log(n, r)


if __name__ == "__main__":
    main()
