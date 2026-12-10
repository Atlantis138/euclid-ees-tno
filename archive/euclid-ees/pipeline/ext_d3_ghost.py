"""PLAN_EXT D3: ghost check for candidates #12 and #15 (both move almost due north).

Check 1: Gaia DR3 stars G < 13 within 20' of each; star->candidate vectors compared between the two (< 10").
Check 2: candidate displacement between epochs vs displacement of the VIS pointing centre (parallel within 20 deg).
Also reported for every other track, as a reference.

usage: python3 ext_d3_ghost.py   -> data/ext_d3_ghost.json
"""
import numpy as np

from common import GAIA_TAP, load, log, save, tap
from ext_common import offsets, tracks


def main():
    T = tracks()
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    rows = tap("SELECT source_id, ra, dec, phot_g_mean_mag AS g FROM gaiadr3.gaia_source WHERE "
               "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',12.84,5.31,0.5)) AND phot_g_mean_mag < 13", GAIA_TAP)
    sra = np.array([float(r["ra"]) for r in rows])
    sde = np.array([float(r["dec"]) for r in rows])
    sg = np.array([float(r["g"]) for r in rows])
    vec = {}
    for n in (12, 15):
        e0 = T[n]["epochs"][0]
        dx, dy = offsets(e0["ra"], e0["dec"], sra, sde)        # star -> candidate
        near = np.hypot(dx, dy) < 1200
        vec[n] = [dict(g=float(g), ra=float(a), dec=float(d), dx=float(x), dy=float(y))
                  for g, a, d, x, y in zip(sg[near], sra[near], sde[near], dx[near], dy[near])]
    pairs = []
    for a in vec[12]:
        for b in vec[15]:
            d = float(np.hypot(a["dx"] - b["dx"], a["dy"] - b["dy"]))
            pairs.append(dict(star12=(a["ra"], a["dec"], a["g"]), star15=(b["ra"], b["dec"], b["g"]), diff_arcsec=d))
    pairs.sort(key=lambda p: p["diff_arcsec"])
    check1 = bool(pairs and pairs[0]["diff_arcsec"] < 10)
    # check 2
    out2 = {}
    for n, t in T.items():
        ep = t["epochs"]
        res = []
        for e1, e2 in zip(ep[:-1], ep[1:]):
            p1, p2 = inv[e1["obs"]]["vis"][0], inv[e2["obs"]]["vis"][0]
            mx, my = offsets(e2["ra"], e2["dec"], e1["ra"], e1["dec"])
            px, py = offsets(p2["ra"], p2["dec"], p1["ra"], p1["dec"])
            ang = float(abs((np.degrees(np.arctan2(mx, my) - np.arctan2(px, py)) + 180) % 360 - 180))
            res.append(dict(obs=(e1["obs"], e2["obs"]), move_arcsec=(float(mx), float(my)), pointing_arcsec=(float(px), float(py)),
                            angle_deg=ang, ratio=float(np.hypot(mx, my) / max(np.hypot(px, py), 1e-6))))
        ratios = [r["ratio"] for r in res]
        out2[n] = dict(steps=res, parallel=bool(all(r["angle_deg"] < 20 for r in res)),
                       fixed_ratio=bool(len(ratios) > 1 and np.ptp(ratios) / np.mean(ratios) < 0.2))
    c2 = {n: out2[n]["parallel"] and out2[n]["fixed_ratio"] for n in (12, 15)}
    log("check1 closest vector difference:", pairs[0]["diff_arcsec"] if pairs else None, "n stars", len(vec[12]), len(vec[15]))
    log("check2:", {n: [round(s["angle_deg"], 1) for s in out2[n]["steps"]] for n in (12, 15)})
    save("ext_d3_ghost.json", dict(
        note="PLAN_EXT D3. check1: Gaia DR3 G<13 within 20'; star->candidate vectors compared between #12 and #15. "
             "check2: candidate step vs VIS pointing-centre step between consecutive stacks.",
        n_bright_stars={12: len(vec[12]), 15: len(vec[15])}, closest_pairs=pairs[:5], check1_ghost=check1,
        check2={n: out2[n] for n in (12, 15)}, check2_ghost=c2,
        verdict={n: bool(check1 or c2[n]) for n in (12, 15)},
        other_tracks_check2={n: dict(parallel=v["parallel"], angles=[round(s["angle_deg"], 1) for s in v["steps"]])
                             for n, v in out2.items() if n not in (12, 15)}))


if __name__ == "__main__":
    main()
