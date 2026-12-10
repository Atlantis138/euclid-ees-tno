"""PLAN_EXT D2: NISP blank-field control.

For each of the 18 phase-0 candidates, 10 fake tracks = the real track shifted by 6-60" in a random
direction (seed 20261210), measured exactly as 11_nisp.py does (same frames, 0.45" aperture, annulus
background, per-band aperture correction from data/nisp.json) and combined across stacks exactly as
12_report.py does.  Offset 0 (the real track) is re-measured as a reproduction check.

usage: python3 ext_d2_nisp_blank.py      -> data/ext_d2_nisp.json
"""
import concurrent.futures as cf
import importlib
import json
import os
import threading

import numpy as np
import sep

from common import WORK, load, log, save
from ext_common import tracks

nis = importlib.import_module("11_nisp")
CANDS = [1, 2, 3, 4, 5, 6, 8, 9, 11, 12, 13, 15, 16, 17, 18, 19, 21, 22]
NFAKE = 10
APCOR = {b: v["apcor"] for b, v in load("nisp.json")["band_checks"].items()}
_lock = threading.Lock()
_idx = {}


def index(oid, name):
    key = (oid, name)
    with _lock:
        if key not in _idx:
            _idx[key] = threading.Lock()
        lk = _idx[key]
    with lk:
        return nis.nir_index(oid, name)


def measure(oid, f, ra, dec):
    idx = index(oid, f["file"])
    loc = nis.locate(idx, ra, dec)
    if loc is None:
        return None
    k, h, x, y = loc
    H = nis.HALF
    yi, xi = int(round(y)), int(round(x))
    sci = nis.rows(oid, f["file"], idx[k], yi - H, yi + H + 1)[:, xi - H:xi + H + 1]
    rms = nis.rows(oid, f["file"], idx[k + 1], yi - H, yi + H + 1)[:, xi - H:xi + H + 1]
    cx, cy = x - (xi - H), y - (yi - H)
    yy, xx = np.mgrid[:sci.shape[0], :sci.shape[1]]
    r = np.hypot(xx - cx, yy - cy)
    ann = sci[(r > 6) & (r < 15) & np.isfinite(sci)]
    for _ in range(3):
        mu, sd = np.median(ann), 1.4826 * np.median(np.abs(ann - np.median(ann)))
        ann = ann[np.abs(ann - mu) < 3 * sd]
    bg, sd = float(np.median(ann)), float(1.4826 * np.median(np.abs(ann - np.median(ann))))
    img = np.ascontiguousarray(np.nan_to_num(sci - bg), dtype=np.float32)
    er = np.ascontiguousarray(np.nan_to_num(rms, nan=1e6), dtype=np.float32)
    fl, fe, _ = sep.sum_circle(img, [cx], [cy], nis.R_AP, err=er, subpix=7)
    fe_bg = sd * np.sqrt(np.pi * nis.R_AP ** 2)
    ac = APCOR[f["band"]]
    F, E = float(fl[0] * ac), float(max(fe[0], fe_bg) * ac)
    return dict(band=f["band"], flux_e=F, err_e=E, zpab=float(h["ZPAB"]))


def combine_obs(meas):
    """Per stack and band, as 11_nisp.main()."""
    res = {}
    for band in ("Y", "J", "H"):
        ms = [q for q in meas if q and q["band"] == band]
        if not ms:
            continue
        w = np.array([1 / q["err_e"] ** 2 for q in ms])
        F = float((w * [q["flux_e"] for q in ms]).sum() / w.sum())
        E = float(1 / np.sqrt(w.sum()))
        zp = float(np.mean([q["zpab"] for q in ms]))
        res[band] = dict(n=len(ms), snr=F / E, mag=zp - 2.5 * np.log10(F) if F > 0 else None)
    return res


def combine_all(per_obs):
    """Across stacks, as 12_report.py."""
    allm = [v[b]["mag"] for v in per_obs.values() for b in v if (v[b].get("snr") or 0) > 3 and v[b].get("mag") is not None]
    med = float(np.median(allm)) if len(allm) >= 3 else None
    col = {}
    for b in ("Y", "J", "H"):
        vals = [v[b] for v in per_obs.values() if b in v]
        vals = [v for v in vals if v.get("snr") is not None and v["n"] > 0 and v.get("mag") is not None]
        if med is not None:
            vals = [v for v in vals if abs(v["mag"] - med) < 1.0 or v["snr"] < 3]
        if vals:
            w = np.array([v["snr"] for v in vals])
            fl = np.array([10 ** (-0.4 * v["mag"]) for v in vals])
            ef = fl / np.maximum(np.abs(w), 1e-3)
            wt = 1 / ef ** 2
            fm_ = float(np.sum(fl * wt) / np.sum(wt))
            ef_ = float(1 / np.sqrt(np.sum(wt)))
            col[b] = round(fm_ / ef_, 2)
        # a band whose every stack has a negative flux has no 'mag' and so no entry (as in 12_report)
    return col


def run_track(n, t, k, off, inv):
    ep = t["epochs"]
    jd = np.array([e["jd"] for e in ep])
    pr = np.polyfit(jd - jd[0], [e["ra"] for e in ep], 1)
    pd = np.polyfit(jd - jd[0], [e["dec"] for e in ep], 1)
    per = {}
    for e in ep:
        meas = []
        for f in inv[e["obs"]]["nisp"]:
            tj = f["mjd"] + 2400000.5 + f["exp"] / 2 / 86400
            ra, de = float(np.polyval(pr, tj - jd[0])), float(np.polyval(pd, tj - jd[0]))
            ra += off[0] / 3600 / np.cos(np.radians(de))
            de += off[1] / 3600
            meas.append(measure(e["obs"], f, ra, de))
        per[e["obs"]] = combine_obs(meas)
    return n, k, off, combine_all(per)


def main():
    T = tracks()
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    rng = np.random.default_rng(20261210)
    jobs = []
    for n in CANDS:
        jobs.append((n, T[n], -1, (0.0, 0.0), inv))
        for k in range(NFAKE):
            r, a = rng.uniform(6, 60), rng.uniform(0, 2 * np.pi)
            jobs.append((n, T[n], k, (float(r * np.sin(a)), float(r * np.cos(a))), inv))
    out = {}
    with cf.ThreadPoolExecutor(8) as ex:
        futs = [ex.submit(run_track, *j) for j in jobs]
        for i, fu in enumerate(cf.as_completed(futs)):
            n, k, off, col = fu.result()
            out.setdefault(n, {})[k] = dict(offset=off, snr=col)
            if i % 20 == 0:
                log(i, len(jobs), n, k, col)
    fake = [v for n in out for k, v in out[n].items() if k != -1]
    det = [any((s or 0) >= 5 for s in v["snr"].values()) for v in fake]
    real = {n: out[n][-1]["snr"] for n in out}
    p = float(np.mean(det))
    from scipy.stats import binom
    n_real = sum(any((s or 0) >= 5 for s in real[n].values()) for n in real)
    save("ext_d2_nisp.json", dict(
        note="PLAN_EXT D2. Fake tracks = real track shifted 6-60\" (seed 20261210); measured as 11_nisp.py and "
             "combined as 12_report.py. 'real' = offset 0, re-measured now (reproduction check).",
        n_fake=len(fake), n_fake_any_band_snr5=int(sum(det)), p_any_band_snr5=round(p, 4),
        p_band_snr5={b: round(float(np.mean([(v["snr"].get(b) or 0) >= 5 for v in fake])), 4) for b in ("Y", "J", "H")},
        n_real_any_band_snr5=int(n_real), n_real=len(real),
        binom_p_ge_12_of_18=float(binom.sf(11, 18, p)),
        binom_p_ge_nreal=float(binom.sf(n_real - 1, len(real), p)),
        real=real, fakes={n: {k: v for k, v in out[n].items() if k != -1} for n in out}))
    log("fake any-band S/N>=5:", sum(det), "/", len(fake), "p =", p, "real:", n_real, "/", len(real))


if __name__ == "__main__":
    main()
