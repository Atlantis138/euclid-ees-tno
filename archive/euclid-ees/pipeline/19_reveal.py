"""Phase 1, P5: reveal and vetting of the frozen track list (PHASE1_PLAN.md section 6).

Refuses to run unless data/phase1_tracks.json is committed and unchanged (blind reveal).

For every track: 6" stamps of the stack (STK) at the track position in each detection epoch, and at the
FIRST detection's sky position in every epoch (a real mover leaves that spot). Numerical checks for the
four pre-registered rejection rules:
  1. static residue: aperture S/N (r = 2.5 px) at the first-epoch position in every stack where the
     fitted track (rate x time since the first detection) has moved >= 0.4" away (D11); S/N >= 5 in any of
     them -> reject. (Too slow to move 0.4": untestable, noted.)
  2. bright star: a Gaia G < 17 star or a catalogue source with VIS < 17 within 20" of any detection ->
     reject. Diffraction spikes and ghosts: by eye from the stamps.
  3. edge / gap: the stamp clipped by the stack border, or a zero-weight region within 2" of a detection
     that reaches the 6" stamp border and spans >= 40 px (D12; smaller interior zero-weight holes, i.e.
     masked cosmic rays, are noted for the eye check; the literal any-zero hits are kept as rule3_literal).
  4. not point-like: by eye (cosmic-ray residue, part of a galaxy); fr is listed as an aid.
Rules 2 (spikes/ghosts) and 4 are decided by eye and recorded in data/phase1_vet_eye.json as
{name: {"reject": bool, "rule": "2"|"4"|null, "why": "..."}}; this script merges them when present.

usage: python3 euclid-ees/pipeline/19_reveal.py [--stamps-only | --rule3-scan]
Output: work/look/p1_<name>.png, data/phase1_vet.json
"""
import os
import subprocess
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.wcs import FITSFixedWarning  # noqa: E402

from common import DATA, WORK, load, log, save, stack_cutout  # noqa: E402

warnings.simplefilter("ignore", FITSFixedWarning)
HALF = 30            # px: 6" stamps
LOOK = os.path.join(WORK, "look")
os.makedirs(LOOK, exist_ok=True)


def frozen():
    repo = os.path.dirname(os.path.dirname(DATA))
    rel = os.path.relpath(os.path.join(DATA, "phase1_tracks.json"), repo)
    tracked = subprocess.run(["git", "-C", repo, "ls-files", "--error-unmatch", rel], capture_output=True).returncode == 0
    clean = subprocess.run(["git", "-C", repo, "diff", "--quiet", "HEAD", "--", rel]).returncode == 0
    return tracked and clean


def ap_sn(img, cx, cy, r=2.5):
    bg = np.median(img)
    rms = 1.4826 * np.median(np.abs(img - bg))
    yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
    m = np.hypot(xx - cx, yy - cy) <= r
    return float((img[m] - bg).sum() / (rms * np.sqrt(m.sum()))), bg, rms


def bright_near(oid, ra, dec, radius=20.0):
    out = []
    g = os.path.join(WORK, "gaia", oid + ".npz")
    if not os.path.exists(g):
        g = os.path.join(WORK, "gaia.npz")   # phase-0 subset: one shared Gaia box (06_astrometry)
    if os.path.exists(g):
        z = np.load(g)
        d = np.hypot((z["ra"] - ra) * np.cos(np.radians(dec)), z["dec"] - dec) * 3600
        m = (d < radius) & (z["phot_g_mean_mag"] < 17)
        out += [dict(src="Gaia", G=round(float(a), 2), sep=round(float(b), 1)) for a, b in zip(z["phot_g_mean_mag"][m], d[m])]
    c = np.load(os.path.join(WORK, "cat", oid + ".npz"))
    near = np.abs(c["dec_c"] - dec) < radius / 3600
    d = np.hypot((c["ra_c"][near] - ra) * np.cos(np.radians(dec)), c["dec_c"][near] - dec) * 3600
    mg = c["mag"][near]
    m = (d < radius) & (mg < 17)
    out += [dict(src="VIS", mag=round(float(a), 2), sep=round(float(b), 1)) for a, b in zip(mg[m], d[m])]
    return out


def wgt_holes(obs, ra, dec):
    """Zero-weight structure within 2" of a position in the stack weight map (D11): whether the 6" stamp is
    clipped by the stack border, and each zero-weight connected region that reaches within 2" (area in px,
    largest extent in px, whether it reaches the stamp border)."""
    from scipy import ndimage
    w = stack_cutout(obs, ra, dec, HALF, kind="wgt")
    if w is None:
        return dict(clipped=True, holes=[])
    wi, x0, y0, _, xf, yf = w
    cx, cy = xf - x0, yf - y0
    clipped = wi.shape != (2 * HALF + 1, 2 * HALF + 1)
    yy, xx = np.mgrid[:wi.shape[0], :wi.shape[1]]
    near = np.hypot(xx - cx, yy - cy) <= 20
    z = wi <= 0
    lab, _ = ndimage.label(z)
    holes = []
    for lb in sorted(set(lab[near & z].ravel()) - {0}):
        ys, xs = np.nonzero(lab == lb)
        holes.append(dict(area=int(ys.size), extent=int(max(np.ptp(ys), np.ptp(xs)) + 1),
                          border=bool(ys.min() == 0 or xs.min() == 0 or ys.max() == wi.shape[0] - 1
                                      or xs.max() == wi.shape[1] - 1)))
    return dict(clipped=bool(clipped), holes=holes)


def recheck_rule3(t):
    """WGT-only pass (D11): zero-weight structure near every detection of a track."""
    return t["name"], [dict(obs=d["obs"], **wgt_holes(d["obs"], d["ra"], d["dec"])) for d in sorted(t["dets"], key=lambda d: d["jd"])]


def vet_track(t, draw=True):
    dets = sorted(t["dets"], key=lambda d: d["jd"])
    ra0, de0 = dets[0]["ra"], dets[0]["dec"]
    n = len(dets)
    rec = dict(name=t["name"], tier=t["tier"], rate=t["rate"], mags=t["mags"], ident=t.get("ident"),
               ra0=ra0, dec0=de0, epochs=[], auto_reject=[])
    if draw:
        fig, ax = plt.subplots(2, n, figsize=(2.3 * n, 4.9), squeeze=False)
    static_tested = False
    for k, d in enumerate(dets):
        e = dict(obs=d["obs"], mag=d["mag"], snr=d["snr"], fr=d["fr"])
        moved = np.hypot((d["ra"] - ra0) * np.cos(np.radians(de0)), d["dec"] - de0) * 3600
        e["moved_arcsec"] = round(float(moved), 3)
        model_moved = t["rate"] * (d["jd"] - dets[0]["jd"]) * 24
        e["model_moved_arcsec"] = round(float(model_moved), 3)
        for row, (r_, d_) in enumerate([(d["ra"], d["dec"]), (ra0, de0)]):
            cut = stack_cutout(d["obs"], r_, d_, HALF)
            if cut is None:
                continue
            img, x0, y0, _, xf, yf = cut
            cx, cy = xf - x0, yf - y0
            sn, bg, rms = ap_sn(img, cx, cy)
            if row == 0:
                e["mover_sn"] = round(sn, 1)
                w = stack_cutout(d["obs"], r_, d_, HALF, kind="wgt")
                if w is not None:
                    wi = w[0]
                    yy, xx = np.mgrid[:wi.shape[0], :wi.shape[1]]
                    near = np.hypot(xx - cx, yy - cy) <= 20
                    e["min_wgt_rel_2arcsec"] = round(float(wi[near].min() / np.median(wi[wi > 0])), 3) if (wi > 0).any() else 0.0
                    if wi.shape != (2 * HALF + 1, 2 * HALF + 1) or wi[near].min() <= 0:
                        rec["auto_reject"].append(dict(rule="3", obs=d["obs"], why="zero weight within 2\" (edge/gap)"))
            else:
                e["static_sn"] = round(sn, 1)
                if model_moved >= 0.4 and k > 0:   # D11: where the fitted track says it has left the spot
                    static_tested = True
                    if sn >= 5:
                        rec["auto_reject"].append(dict(rule="1", obs=d["obs"], why=f"S/N {sn:.1f} at first-epoch position"))
            if draw:
                a = ax[row, k]
                a.imshow(img - bg, origin="lower", cmap="gray_r", vmin=-2 * rms, vmax=8 * rms)
                a.plot([cx - 9, cx - 4], [cy, cy], color="#e76624", lw=1.5)
                a.plot([cx, cx], [cy + 4, cy + 9], color="#e76624", lw=1.5)
                a.set_xticks([])
                a.set_yticks([])
                a.set_title(f"{d['obs']} t={(d['jd'] - dets[0]['jd']) * 24:.1f} h\nVIS {d['mag']:.2f} S/N {d['snr']:.0f}"
                            if row == 0 else f"first-epoch pos. S/N {sn:.1f}", fontsize=7)
        b = bright_near(d["obs"], d["ra"], d["dec"])
        if b:
            e["bright_within_20arcsec"] = b
            rec["auto_reject"].append(dict(rule="2", obs=d["obs"], why=f"{len(b)} source(s) brighter than 17 within 20\""))
        rec["epochs"].append(e)
    rec["static_test"] = "done" if static_tested else "untestable (moved < 0.4\")"
    if draw:
        title = f"{t['name']}  tier {t['tier']}  {t['rate']:.3f}\"/h  PA {t['pa']:.0f}"
        if t.get("ident"):
            title += f"  = {t['ident']['name']}"
        fig.suptitle(title, fontsize=9)
        fig.savefig(os.path.join(LOOK, f"p1_{t['name']}.png"), dpi=110, bbox_inches="tight")
        plt.close(fig)
    return rec


def main(argv):
    if not frozen():
        log("data/phase1_tracks.json is not committed (or has changed): refusing to reveal")
        return 1
    P = load("phase1_tracks.json")
    if "--rule3-scan" in argv:   # D11: zero-weight structure near every detection, weight maps only
        res = {}
        with Pool(6) as pool:
            for name, eps in pool.imap_unordered(recheck_rule3, P["tracks"], chunksize=2):
                res[name] = eps
        log("zero-weight scan done:", len(res), "tracks")
        save("phase1_wgt_holes.json", dict(note="D11: zero-weight connected regions reaching within 2\" of each "
                                                "detection in the stack weight map (area px, extent px, reaches "
                                                "the 6\" stamp border); clipped = stamp cut by the stack border.",
                                           tracks=res))
        return 0
    eye_p = os.path.join(DATA, "phase1_vet_eye.json")
    eye = load("phase1_vet_eye.json") if os.path.exists(eye_p) else {}
    old = {r["name"]: r for r in load("phase1_vet.json")["tracks"]} if os.path.exists(os.path.join(DATA, "phase1_vet.json")) else {}
    holes_p = os.path.join(DATA, "phase1_wgt_holes.json")
    holes = load("phase1_wgt_holes.json")["tracks"] if os.path.exists(holes_p) else None
    out = []
    todo = [t for t in P["tracks"] if "--stamps-only" in argv or t["name"] not in old]
    fresh = {}
    if todo:
        log(len(todo), "tracks to vet")
        with Pool(6) as pool:  # remote range reads: I/O bound
            for rec in pool.imap_unordered(vet_track, todo, chunksize=2):
                fresh[rec["name"]] = rec
                log(rec["name"], rec["static_test"], [r["rule"] for r in rec["auto_reject"]])
    for t in P["tracks"]:
        rec = fresh.get(t["name"]) or old.get(t["name"])
        rec = {k: v for k, v in rec.items() if k not in ("eye", "verdict", "reasons")}
        if holes is not None and t["name"] in holes:
            # D12: rule 3 = edge or gap only (stamp clipped by the stack border, or a zero-weight region within
            # 2" that reaches the 6" stamp border and spans >= 40 px); small interior holes (masked cosmic rays)
            # are noted for the eye check. The literal "any zero weight within 2"" hits are kept for the record.
            if "rule3_literal" not in rec:   # first pass over a record made by vet_track
                rec["rule3_literal"] = sorted({a["obs"] for a in rec["auto_reject"] if a["rule"] == "3"})
            rec["auto_reject"] = [a for a in rec["auto_reject"] if a["rule"] != "3"]
            small = []
            for e in holes[t["name"]]:
                big = [h for h in e["holes"] if h["border"] and h["extent"] >= 40]
                if e["clipped"] or big:
                    rec["auto_reject"].append(dict(rule="3", obs=e["obs"], why="stack border or gap within 2\" (D12)"))
                elif e["holes"]:
                    small.append(dict(obs=e["obs"], holes=e["holes"]))
            rec["small_holes"] = small
        ey = eye.get(t["name"])
        if ey is not None:
            rec["eye"] = ey
        rules = sorted({r["rule"] for r in rec["auto_reject"]} | ({ey["rule"]} if ey and ey.get("reject") else set()))
        if t.get("ident"):
            rec["verdict"] = "identified"
        elif rules:
            rec["verdict"] = "rejected"
        elif ey is None:
            rec["verdict"] = "awaiting eye check"
        else:
            rec["verdict"] = "kept"
        rec["reasons"] = rules
        out.append(rec)
    cnt = {}
    for r in out:
        cnt[r["verdict"]] = cnt.get(r["verdict"], 0) + 1
    log("verdicts", cnt)
    lit = sum(1 for r in out if r["verdict"] != "identified" and r.get("rule3_literal"))
    log("rule 3 literal (any zero weight within 2\") would reject", lit, "unidentified tracks")
    save("phase1_vet.json", dict(note="PHASE1_PLAN 6 rejection rules: 1 static residue, 2 bright star / spike / ghost, "
                                      "3 edge or gap, 4 not point-like. Rules 1-3 (bright stars) automatic; spikes, "
                                      "ghosts and rule 4 by eye (phase1_vet_eye.json).",
                                 counts=cnt, tracks=out))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
