"""PHASE2_PLAN B: NISP formal remeasure.

* real:   the phase-1 per-frame forced photometry (data/nisp_phase1.json), recombined with the new rule;
* blanks: every track (kept + known) shifted twice by 6-60" (seed 20261212), measured exactly like the real ones;
* inject: 200 fake tracks (a real track shifted 6-60", seed 20261213), a point source of VIS 23.5-27 added to every
          NISP stamp before photometry, colours = median VIS - band of the known TNOs.

Combination (same for all three): per observation and band, with >= 3 frames a frame is dropped when it is more
than 5 combined sigma from the median of the others (symmetric); then inverse-variance mean over frames and over
observations. "NISP support" = at least two bands with S/N >= 4.

usage: python3 27_nisp.py blanks | inject | summary | plot
"""
import collections
import concurrent.futures as cf
import importlib
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import WORK, load, log, save  # noqa: E402

nis = importlib.import_module("11_nisp")
D = os.path.join(WORK, "nisp2")
os.makedirs(D, exist_ok=True)
SEED_BLANK, SEED_INJ = 20261212, 20261213
CLIP = 5.0
BINS = [(23.0, 24.5), (24.5, 25.0), (25.0, 25.5), (25.5, 26.0), (26.0, 26.5), (26.5, 27.0)]


# ----------------------------------------------------------------------------------------------- combination
def comb_obs(frames):
    out = {}
    for b in "YJH":
        ms = [q for q in frames if q.get("band") == b and "flux_e" in q]
        if not ms:
            continue
        F = np.array([q["flux_e"] for q in ms]); E = np.array([q["err_e"] for q in ms])
        if len(ms) >= 3:
            keep = []
            for i in range(len(ms)):
                o = np.delete(F, i)
                s = np.sqrt(E[i] ** 2 + (1.2533 * np.median(np.delete(E, i))) ** 2 / len(o))
                keep.append(abs(F[i] - np.median(o)) / s < CLIP)
            keep = np.array(keep)
            F, E = F[keep], E[keep]
        if not len(F):
            continue
        w = 1 / E ** 2
        out[b] = (float((w * F).sum() / w.sum()), float(1 / np.sqrt(w.sum())), float(np.mean([q["zpab"] for q in ms])))
    return out


def track_snr(obsd):
    """{band: S/N} over all observations of one track; fluxes put on a common AB scale (microJy)."""
    acc = collections.defaultdict(list)
    for o in obsd.values():
        for b, (F, E, zp) in comb_obs(o["per_frame"]).items():
            f = 10 ** (-0.4 * (zp - 23.9))
            acc[b].append((F * f, E * f))
    res = {}
    for b, L in acc.items():
        f = np.array([x[0] for x in L]); s = np.array([x[1] for x in L]); w = 1 / s ** 2
        res[b] = float((w * f).sum() / w.sum() * np.sqrt(w.sum()))
    return res


def support(snr):
    return sum(v >= 4 for v in snr.values()) >= 2


# ----------------------------------------------------------------------------------------------- measurement
def shifted(pos, dx, dy):
    def p2(jd):
        p = pos(jd)
        if p is None:
            return None
        return p[0] + dx / 3600 / np.cos(np.radians(p[1])), p[1] + dy / 3600
    return p2


def measure_inject(label, oid, pos, o, ac_cache, mags):
    """nis.measure with a Gaussian point source of AB magnitude mags[band] added to every stamp first.
    The Gaussian width is set so that the r = 1.5 px aperture holds 1/apcor of the flux."""
    orig = nis.rows
    meas = []
    for f in o["nisp"]:
        jd = f["mjd"] + 2400000.5 + f["exp"] / 2 / 86400
        p = pos(jd)
        if p is None:
            continue
        band = f["band"]
        idx = nis.nir_index(oid, f["file"])
        loc = nis.locate(idx, *p)
        if loc is None:
            meas.append(dict(band=band, jd=jd, status="off detector / gap"))
            continue
        k, h, x, y = loc
        H = nis.HALF
        yi, xi = int(round(y)), int(round(x))
        sci = orig(oid, f["file"], idx[k], yi - H, yi + H + 1)[:, xi - H:xi + H + 1]
        rms = orig(oid, f["file"], idx[k + 1], yi - H, yi + H + 1)[:, xi - H:xi + H + 1]
        cx, cy = x - (xi - H), y - (yi - H)
        ac = ac_cache[band][0]
        s = nis.R_AP / np.sqrt(-2 * np.log(1 - 1 / ac))
        Ftot = 10 ** (-0.4 * (mags[band] - float(h["ZPAB"])))
        yy, xx = np.mgrid[:sci.shape[0], :sci.shape[1]]
        sci = sci + Ftot * np.exp(-((xx - cx) ** 2 + (yy - cy) ** 2) / (2 * s * s)) / (2 * np.pi * s * s)
        meas.append(_phot(sci, rms, cx, cy, band, jd, h, ac))
    return dict(per_frame=meas)


def _phot(sci, rms, cx, cy, band, jd, h, ac):
    import sep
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
    F, E = float(fl[0] * ac), float(max(fe[0], fe_bg) * ac)
    return dict(band=band, jd=round(jd, 6), det=h["EXTNAME"], flux_e=round(F, 2), err_e=round(E, 2),
                snr=round(F / E, 2), zpab=round(float(h["ZPAB"]), 4))


def _ac():
    return {b: (v["apcor"],) for b, v in load("nisp_phase1.json")["band_checks"].items()}


def _run(jobs, path, fn):
    out = json.load(open(path)) if os.path.exists(path) else {}
    todo = [j for j in jobs if j[1] not in out.get(j[0], {})]
    log(len(jobs), "jobs,", len(todo), "to do ->", os.path.basename(path))
    with cf.ThreadPoolExecutor(int(os.environ.get("NISP_THREADS", 24))) as ex:
        for n, (lab, oid, r) in enumerate(ex.map(fn, todo)):
            out.setdefault(lab, {})[oid] = r
            if n % 200 == 0:
                log(n, len(todo))
                json.dump(out, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
    json.dump(out, open(path + ".tmp", "w")); os.replace(path + ".tmp", path)
    return out


def cmd_blanks():
    T, inv = nis.targets(True)
    AC = _ac()
    labels = sorted({l for l, _, _ in T})
    rng = np.random.default_rng(SEED_BLANK)
    offs = {}
    for l in labels:
        offs[l] = []
        for k in range(2):
            r, a = rng.uniform(6, 60), rng.uniform(0, 2 * np.pi)
            offs[l].append((float(r * np.sin(a)), float(r * np.cos(a))))
    json.dump(offs, open(os.path.join(D, "blank_offsets.json"), "w"))
    jobs = [(f"{l}#{k}", oid, shifted(pos, *offs[l][k])) for l, oid, pos in T for k in range(2)]
    _run(jobs, os.path.join(D, "blanks.json"),
         lambda j: (j[0], j[1], nis.measure(j[0], j[1], j[2], inv[j[1]], AC)))


def colours():
    """Median VIS - band of the known TNOs that phase 1 measured with S/N >= 5 in that band."""
    N = load("nisp_phase1.json")["targets"]
    pg = {t["name"]: t for t in load("page1.json")["tracks"]}
    known = {t["ident"]: t for t in pg.values() if t.get("ident")} if any("ident" in t for t in pg.values()) else {}
    col = collections.defaultdict(list)
    for lab, obsd in N.items():
        if lab.startswith("P1-"):
            continue
        t = known.get(lab)
        vis = t["vis"] if t else None
        if vis is None:
            continue
        for b in "YJH":
            for o in obsd.values():
                c = o["combined"].get(b)
                if c and c["snr"] >= 5 and c["mag"]:
                    col[b].append(vis - c["mag"])
    return {b: float(np.median(v)) for b, v in col.items()}, {b: len(v) for b, v in col.items()}


def cmd_inject():
    T, inv = nis.targets(True)
    AC = _ac()
    col, ncol = colours()
    log("colours VIS-band", col, ncol)
    labels = sorted({l for l, _, _ in T if l.startswith("P1-")})
    rng = np.random.default_rng(SEED_INJ)
    fakes = {}
    for i in range(200):
        l = str(rng.choice(labels))
        r, a = rng.uniform(6, 60), rng.uniform(0, 2 * np.pi)
        vis = float(rng.uniform(23.5, 27.0))
        fakes[f"F{i:03d}"] = dict(src=l, dx=float(r * np.sin(a)), dy=float(r * np.cos(a)), vis=vis,
                                  mags={b: vis - col[b] for b in "YJH"})
    json.dump(dict(colours=col, n_colour=ncol, fakes=fakes), open(os.path.join(D, "fakes.json"), "w"))
    bysrc = collections.defaultdict(list)
    for l, oid, pos in T:
        bysrc[l].append((oid, pos))
    jobs = [(fk, oid, shifted(pos, f["dx"], f["dy"]), f["mags"]) for fk, f in fakes.items() for oid, pos in bysrc[f["src"]]]
    _run(jobs, os.path.join(D, "inject.json"),
         lambda j: (j[0], j[1], measure_inject(j[0], j[1], j[2], inv[j[1]], AC, j[3])))


# ----------------------------------------------------------------------------------------------- summary
def binom(k, n):
    if n == 0:
        return None, None
    p = k / n
    return p, float(np.sqrt(max(p * (1 - p), 1 / n ** 2) / n))


def cmd_summary():
    pg = {t["name"]: t for t in load("page1.json")["tracks"]}
    N = load("nisp_phase1.json")["targets"]
    B = json.load(open(os.path.join(D, "blanks.json")))
    I = json.load(open(os.path.join(D, "inject.json"))) if os.path.exists(os.path.join(D, "inject.json")) else {}
    F = json.load(open(os.path.join(D, "fakes.json")))["fakes"] if I else {}
    kept = {n for n, t in pg.items() if t["st"] == "kept"}
    real = {n: track_snr(N[n]) for n in kept if n in N}
    blank = {lab: track_snr(v) for lab, v in B.items()}
    inj = {k: track_snr(v) for k, v in I.items()}
    rows, per = [], {}
    for lo, hi in BINS:
        nm = [n for n in real if lo <= pg[n]["vis"] < hi]
        bb = [l for l in blank if l.split("#")[0] in kept and lo <= pg[l.split("#")[0]]["vis"] < hi]
        ii = [k for k in inj if lo <= F[k]["vis"] < hi]
        ko, kb, kr = (sum(support(real[n]) for n in nm), sum(support(blank[l]) for l in bb),
                      sum(support(inj[k]) for k in ii))
        po, eo = binom(ko, len(nm)); pb, eb = binom(kb, len(bb)); pr, er = binom(kr, len(ii))
        valid = pb is not None and pb < 0.05
        pur = pur_e = None
        if valid and pr is not None and po is not None and pr - pb > 0.05:
            pur = (po - pb) / (pr - pb)
            pur_e = float(np.sqrt(eo ** 2 + (pur * er) ** 2 + ((1 - pur) * eb) ** 2) / (pr - pb))
        rows.append(dict(bin=[lo, hi], n_real=len(nm), k_real=ko, p_obs=po, n_blank=len(bb), k_blank=kb, p_b=pb,
                         n_inj=len(ii), k_inj=kr, p_r=pr, valid=valid, purity=pur, purity_err=pur_e))
        for n in nm:
            per[n] = dict(snr={b: round(v, 2) for b, v in real[n].items()}, support=support(real[n]),
                          bin_valid=valid)
    # known bodies, for reference
    known = {}
    for n, t in pg.items():
        if t["st"] == "known" and t.get("ident") in N:
            s = track_snr(N[t["ident"]])
            known[n] = dict(ident=t["ident"], vis=t["vis"], support=support(s), snr={b: round(v, 2) for b, v in s.items()})
    out = dict(rule="per obs+band >= 3 frames: drop a frame > 5 sigma from the median of the others; "
                    ">= 2 bands with S/N >= 4", bins=rows, tracks=per, known_tracks=known,
               n_blank_total=len(blank), k_blank_total=sum(support(v) for v in blank.values()))
    save("nisp_phase2.json", out)
    for r in rows:
        log(r)
    log("known support", sum(v["support"] for v in known.values()), "/", len(known))


def cmd_plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    S = load("nisp_phase2.json")
    FIG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "figures")
    x = np.array([np.mean(r["bin"]) for r in S["bins"]])
    lab = [f"{r['bin'][0]}–{r['bin'][1]}" for r in S["bins"]]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    ax = axs[0]
    for key, col, nm, mk in (("p_r", "#1971c2", "injected fakes", "s"), ("p_obs", "#d9480f", "candidate tracks", "o"),
                             ("p_b", "#868e96", "blank (shifted) tracks", "^")):
        y = np.array([r[key] if r[key] is not None else np.nan for r in S["bins"]], float)
        n = np.array([r["n_" + {"p_r": "inj", "p_obs": "real", "p_b": "blank"}[key]] for r in S["bins"]], float)
        e = np.sqrt(np.clip(y * (1 - y), 1 / np.maximum(n, 1) ** 2, None) / np.maximum(n, 1))
        ax.errorbar(x, y, yerr=e, color=col, marker=mk, ms=6, lw=1.5, capsize=3, label=nm)
    ax.axhline(0.05, color="#868e96", lw=0.8, ls="--")
    ax.text(x[-1] + 0.2, 0.06, "5%", color="#868e96", fontsize=8, ha="right")
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8)
    ax.set_xlabel("Euclid VIS magnitude"); ax.set_ylabel("fraction with NISP support (≥2 bands S/N≥4)")
    ax.set_ylim(-0.02, 1.05); ax.legend(frameon=False, fontsize=8.5, loc="upper right")
    ax.grid(alpha=0.25)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax = axs[1]
    for r, xx in zip(S["bins"], x):
        po, pb, pr = r["p_obs"], r["p_b"], r["p_r"]
        if r["purity"] is not None:
            ax.errorbar(xx, r["purity"], yerr=r["purity_err"], fmt="o", color="#d9480f", ms=7, capsize=3)
            ax.text(xx + 0.06, r["purity"] + 0.08, f"{r['k_real']}/{r['n_real']}", fontsize=7.5, color="0.35")
        elif pr is not None and pb is not None and pr - pb > 0.05:
            pu = (po - pb) / (pr - pb)
            ax.plot(xx, pu, "o", mfc="white", mec="#868e96", ms=7)
            ax.text(xx + 0.06, pu + 0.08, f"p_b {pb:.0%}", fontsize=7.5, color="#868e96")
        else:
            ax.text(xx, 0.0, "no power", ha="center", fontsize=7.5, color="#868e96")
    ax.plot([], [], "o", mfc="white", mec="#868e96", label="blank rate ≥ 5%: not counted")
    ax.plot([], [], "o", color="#d9480f", label="counted (blank rate < 5%)")
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.axhline(1, color="0.6", lw=0.8)
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8)
    ax.set_ylim(-0.3, 1.5); ax.set_xlabel("Euclid VIS magnitude")
    ax.set_ylabel("estimated fraction of real bodies")
    ax.set_title("(p_obs − p_blank) / (p_inject − p_blank)", fontsize=9)
    ax.grid(alpha=0.25)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout(); fig.savefig(os.path.join(FIG, "p2_nisp.png"), dpi=150); plt.close(fig)


if __name__ == "__main__":
    {"blanks": cmd_blanks, "inject": cmd_inject, "summary": cmd_summary, "plot": cmd_plot}[sys.argv[1]]()
