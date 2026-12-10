"""Phase 1, P2/P3: tiled moving-object search over the whole EES (PHASE1_PLAN.md sections 3-5).

The strip is cut into RA tiles 0.3 deg wide. A tile is searched once every observation whose footprint
touches [ra_a - 0.02, ra_b + 0.02] has its astrometric catalogue. Only sources inside that RA range are
loaded. A track belongs to the tile that contains its EARLIEST detection. For each tile:
  - the real search (static test, tier 1, tier 2, identification against known.json + SkyBoT),
  - 4 null runs (stack k shifted by k*S in Dec after the static test; S = 150, 300, 450, 600"),
  - one fake run with 70 synthetic movers (VIS 23-27, 0.02-1"/h, 20-100 AU),
  - the area covered by >= 1..4 stacks inside the tile core.
Writes data/tiles/tile_NN.json. Criteria are those of 08_motion.py; the static rule is fixed in
data/phase1_config.json (decision D7).

usage: python3 euclid-ees/pipeline/15_tiles.py [--loop] [--only NN] [--redo]
       --loop: keep going until all tiles are done, waiting for catalogues as they appear
"""
import copy
import importlib
import os
import sys
import time
import urllib.parse
import zipfile

import numpy as np
from matplotlib.path import Path
from scipy.spatial import cKDTree

from common import DATA, SKYBOT, WORK, get, load, log, save

M = importlib.import_module("08_motion")
TILE_W, MARGIN = 0.3, 0.02
NULL_SHIFTS = (150, 300, 450, 600)
N_FAKE = 70
KEEP = ("ra", "dec", "ra_c", "dec_c", "mag", "magerr", "flux", "fluxerr", "flag", "wrel", "fr")
TDIR = os.path.join(DATA, "tiles")


def ra_extent(o):
    p = np.array([q for f in o["vis"] for q in f["poly"]])
    return float(p[:, 0].min()), float(p[:, 0].max())


def tiles(inv):
    """Observations without a DR1 VIS stack (D9) take no part; the tile edges still use all 149."""
    lo = min(ra_extent(o)[0] for o in inv)
    hi = max(ra_extent(o)[1] for o in inv)
    a0 = np.floor(lo * 10) / 10
    edges = np.round(np.arange(a0, hi + TILE_W, TILE_W), 4)
    out = []
    for n, (a, b) in enumerate(zip(edges[:-1], edges[1:])):
        obs = [o["id"] for o in inv if o["stk"] and o["wgt"]
               and ra_extent(o)[0] < b + MARGIN and ra_extent(o)[1] > a - MARGIN]
        out.append(dict(n=n, ra_a=float(a), ra_b=float(b), obs=obs))
    return out


def has_ra_c(oid):
    p = os.path.join(WORK, "cat", oid + ".npz")
    if not os.path.exists(p):
        return False
    try:
        with zipfile.ZipFile(p) as z:
            return "ra_c.npy" in z.namelist()
    except zipfile.BadZipFile:
        return False


def load_tile(inv_by, obs, a, b):
    S = []
    for oid in obs:
        c = np.load(os.path.join(WORK, "cat", oid + ".npz"))
        ra = c["ra_c"]
        sel = (ra >= a - MARGIN) & (ra < b + MARGIN)
        if sel.sum() < 100:
            continue
        cc = {k: c[k][sel] for k in KEEP}
        cc["epoch_jd"] = c["epoch_jd"]
        snr = cc["flux"] / cc["fluxerr"]
        use = (snr >= M.SNR_MIN) & (cc["flag"] <= 1) & (cc["wrel"] > 0.5) & (cc["fr"] < M.FR_MAX) & np.isfinite(cc["mag"])
        o = inv_by[oid]
        S.append(dict(id=oid, t=float(cc["epoch_jd"][0]), c=cc, snr=snr, use=use,
                      tree=cKDTree(M.unitvec(cc["ra_c"], cc["dec_c"])),
                      paths=[Path(np.array(f["poly"])) for f in o["vis"]], nfr=len(o["vis"])))
    S.sort(key=lambda s: s["t"])
    return S


def earliest(t, S):
    byid = {s["id"]: s for s in S}
    d = min(t["dets"], key=lambda d: byid[d["obs"]]["t"])
    s = byid[d["obs"]]
    return float(s["c"]["ra_c"][d["i"]]), float(s["c"]["dec_c"][d["i"]]), s["t"]


def in_core(t, S, a, b):
    ra, _, _ = earliest(t, S)
    return a <= ra < b


def skybot_cone(ra, dec, jd, radius_arcmin=5.0):
    q = urllib.parse.urlencode({"-ep": round(jd, 4), "-ra": ra, "-dec": dec, "-rd": radius_arcmin / 60,
                                "-mime": "text", "-output": "all", "-loc": "500", "-filter": "0",
                                "-objFilter": "111", "-from": "ees-phase1"})
    txt = get(SKYBOT + "?" + q).decode()
    rows, hdr = [], None
    for line in txt.splitlines():
        if line.startswith("#"):
            if "Num" in line and "Name" in line:
                hdr = [h.strip() for h in line.lstrip("# ").split("|")]
            continue
        if line.strip() and hdr:
            r = dict(zip(hdr, [p.strip() for p in line.split("|")]))
            h = r["RA(h)"].split()
            d = r["DE(deg)"].split()
            r["ra"] = (float(h[0]) + float(h[1]) / 60 + float(h[2]) / 3600) * 15
            sgn = -1 if d[0].startswith("-") else 1
            r["dec"] = sgn * (abs(float(d[0])) + float(d[1]) / 60 + float(d[2]) / 3600)
            r["jd"] = jd
            rows.append(r)
    return rows


def identify_tracks(tracks, S, K):
    """known.json (Euclid-centred) via 08_motion.identify, then SkyBoT (geocentric) per unidentified track:
    a 5' cone at the track's first-detection epoch; match within 90" and a compatible rate."""
    M.identify(tracks, S, K, [])
    byid = {s["id"]: s for s in S}
    for t in tracks:
        if t.get("ident"):
            continue
        d0 = t["dets"][0]
        s = byid[d0["obs"]]
        ra, de, jd = float(s["c"]["ra_c"][d0["i"]]), float(s["c"]["dec_c"][d0["i"]]), s["t"]
        try:
            rows = skybot_cone(ra, de, jd)
        except Exception as e:  # noqa: BLE001
            t["skybot_error"] = str(e)[:200]
            continue
        M.identify([t], S, [], rows)
        t["skybot_n_in_5arcmin"] = len(rows)


def core_area(S, a, b):
    de = np.concatenate([np.array(p.vertices)[:, 1] for s in S for p in s["paths"]])
    st = 20 / 3600
    dmid = np.radians(de.mean())
    g = np.mgrid[de.min():de.max():st, a:b:st / np.cos(dmid)]
    pts = np.column_stack([g[1].ravel(), g[0].ravel()])
    n = np.zeros(len(pts), int)
    for s in S:
        n += M.covered(s, pts[:, 0], pts[:, 1])
    return {k: round(float((n >= k).sum() * st * st), 4) for k in (1, 2, 3, 4)}


def run_tile(T, inv_by, K, cfg):
    a, b = T["ra_a"], T["ra_b"]
    t0 = time.time()
    M.STATIC_RULE = cfg["static_rule"]
    base = load_tile(inv_by, T["obs"], a, b)
    if len(base) < 3:
        return dict(tile=T["n"], ra_a=a, ra_b=b, obs=T["obs"], stacks=[], skipped="fewer than 3 stacks")
    out = dict(tile=T["n"], ra_a=a, ra_b=b, obs=T["obs"], static_rule=M.STATIC_RULE,
               stacks=[dict(id=s["id"], jd=s["t"], n=len(s["c"]["ra"]), used=int(s["use"].sum())) for s in base],
               area_core=core_area(base, a, b))
    # ---- real search
    S = base
    M.static_flags(S)
    for s, row in zip(S, out["stacks"]):
        row["nonstatic"] = int(s["nonstatic"].sum())
    t1 = [t for t in M.tier1(S) if in_core(t, S, a, b)]
    t2 = [t for t in M.tier2(S) if in_core(t, S, a, b)]
    identify_tracks(t1 + t2, S, K)
    for t in t1 + t2:
        t["tile"] = T["n"]
        t["earliest"] = earliest(t, S)
    out["tracks"] = t1 + t2
    log(f"tile {T['n']}: {len(t1)} tier-1, {len(t2)} tier-2, {sum(1 for t in t1 + t2 if t.get('ident'))} identified")
    # ---- null runs (fresh copies; static flags on true positions, then shift)
    out["null"] = {}
    for sh in NULL_SHIFTS:
        S = load_tile(inv_by, T["obs"], a, b)
        M.static_flags(S)
        for k, s in enumerate(S):
            if k > 0:
                d = k * sh / 3600
                s["c"]["dec_c"] = s["c"]["dec_c"] + d
                s["tree"] = cKDTree(M.unitvec(s["c"]["ra_c"], s["c"]["dec_c"]))
                s["paths"] = [Path(p.vertices + np.array([0, d])) for p in s["paths"]]
        nt = [t for t in M.tier1(S) + M.tier2(S) if in_core(t, S, a, b)]
        out["null"][str(sh)] = [dict(rate=t["rate"], tier=t["tier"], n=len(t["dets"]), mags=t["mags"]) for t in nt]
    # ---- fakes
    S = load_tile(inv_by, T["obs"], a, b)
    fakes = M.inject_fakes(S, N_FAKE, seed=1000 + T["n"], mag_range=(23.0, 27.0), dist_range=(20.0, 100.0),
                           ra_range=(a, b), max_tries=20000)
    out["fakes_requested"] = N_FAKE
    M.static_flags(S)
    ft = M.tier1(S) + M.tier2(S)
    byid = {s["id"]: s for s in S}
    got = {}
    n_mixed = 0
    for t in ft:
        ids = [int(byid[d["obs"]]["fake_of"][d["i"]]) for d in t["dets"]]
        if ids[0] >= 0 and all(i == ids[0] for i in ids):
            got[ids[0]] = t
        elif any(i >= 0 for i in ids):
            n_mixed += 1
    for f in fakes:
        t = got.get(f["id"])
        f["found_tier"] = t["tier"] if t else None
        if t:
            f["fit_rate"] = t["rate"]
            f["fit_dist"] = t["dist"]
            f["n_det_track"] = len(t["dets"])
        f["n_det"] = len(f.pop("dets"))
    out["fakes"] = fakes
    out["fake_mixed_tracks"] = n_mixed
    out["seconds"] = round(time.time() - t0)
    return out


def main(argv):
    inv = load("inventory.json")["obs"]
    inv_by = {o["id"]: o for o in inv}
    K = load("known.json")["objects"]
    cfg_p = os.path.join(DATA, "phase1_config.json")
    if not os.path.exists(cfg_p):
        log("data/phase1_config.json missing: decision D7 not taken yet")
        return 1
    cfg = load("phase1_config.json")
    os.makedirs(TDIR, exist_ok=True)
    TT = tiles(inv)
    if "--only" in argv:
        TT = [t for t in TT if t["n"] == int(argv[argv.index("--only") + 1])]
    loop = "--loop" in argv
    failed = set()
    while True:
        pending = [T for T in TT if "--redo" in argv or not os.path.exists(os.path.join(TDIR, f"tile_{T['n']:02d}.json"))]
        if not pending:
            log("all tiles done")
            return 0
        ready = [T for T in pending if T["n"] not in failed and all(has_ra_c(o) for o in T["obs"])]
        for T in ready:
            log(f"tile {T['n']} RA {T['ra_a']:.2f}-{T['ra_b']:.2f}: {len(T['obs'])} observations")
            try:
                res = run_tile(T, inv_by, K, cfg)
            except Exception as e:  # noqa: BLE001
                import traceback
                log(f"tile {T['n']} FAILED", e, traceback.format_exc()[-1500:])
                failed.add(T["n"])
                continue
            save(os.path.join(TDIR, f"tile_{T['n']:02d}.json"), res)
            log(f"tile {T['n']} saved in {res.get('seconds')} s")
        if not loop:
            return 0
        if not ready:
            if all(T["n"] in failed for T in pending):
                log("only failed tiles left:", sorted(failed))
                return 1
            time.sleep(120)
        if "--redo" in argv:
            return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
