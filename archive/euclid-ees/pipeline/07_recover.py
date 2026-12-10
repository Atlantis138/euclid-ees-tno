"""S7: recover the known TNOs in the subset stacks.

For each target and each subset observation predicted to contain it:
  * prediction at the stack's effective epoch (frame midpoints incl. D3 offset),
  * candidate sources within R = clip(1.2 * unc3, 1", 40") of the prediction.
A real TNO sits at the same offset from its (slowly drifting) ephemeris in
every stack, while static sources drift through the prediction at the
object's rate. So the recovered source is the offset shared by the most
stacks (within TOL), with S/N >= 5 and not static (no counterpart at the same
sky position in a stack taken >= 3 h apart). Single-stack objects use the
nearest source within max(0.5", unc3) and are flagged 'single'.

For every (target, stack) without a detection the loss reason is written out.

Output: data/recover.json, work/look/recover_<name>.png
"""
import os
import sys

import numpy as np
from astropy.io import fits

from common import WORK, load, log, save, stack_epoch_jd

TOL = 0.25            # arcsec, offset agreement between stacks
SNR_MIN = 5.0


def pred_at(k, oid, jd):
    hs = [x for x in k["hits"] if x["obs"] == oid and x["band"] == "VIS"]
    t = np.array([x["jd"] for x in hs])
    if len(t) == 1:
        return hs[0]["ra"], hs[0]["dec"]
    # hits are at start + exp/2; shift by D3 is a pure time shift -> interpolate in time
    return float(np.interp(jd - 9.3 / 86400, t, [x["ra"] for x in hs])), \
        float(np.interp(jd - 9.3 / 86400, t, [x["dec"] for x in hs]))


def offsets(c, ra, de, R):
    cosd = np.cos(np.radians(de))
    dx = (c["ra_c"] - ra) * cosd * 3600
    dy = (c["dec_c"] - de) * 3600
    i = np.where(np.hypot(dx, dy) < R)[0]
    return i, dx[i], dy[i]


def is_static(cats, oid, ra, de, jd, tol=0.12):
    """True if another stack >= 3 h away has a source within tol" of the same sky position."""
    for o2, c2 in cats.items():
        if o2 == oid or abs(c2["epoch_jd"][0] - jd) < 3 / 24:
            continue
        cosd = np.cos(np.radians(de))
        d = np.hypot((c2["ra_c"] - ra) * cosd, c2["dec_c"] - de) * 3600
        if d.min() < tol:
            return True, o2
    return False, None


def loss_reason(k, oid, ra, de, inv, cats):
    """Why is there no detection? Check the saved stamp (coverage, nearby bright source) and S/N."""
    p = os.path.join(WORK, "stamps", f"{oid}_{k['name'].replace(' ', '_')}.npz")
    if not os.path.exists(p):
        return "no stamp (off stack)"
    s = np.load(p)
    img, wgt = s["img"], s["wgt"]
    from astropy.wcs import WCS
    w = WCS(fits.Header.fromstring(str(s["wcs"])))
    x, y = w.all_world2pix(ra, de, 0)
    xi, yi = int(round(float(x))) - int(s["x0"]), int(round(float(y))) - int(s["y0"])
    if not (0 <= xi < img.shape[1] and 0 <= yi < img.shape[0]):
        return "prediction outside stamp"
    wv = wgt[max(0, yi - 2):yi + 3, max(0, xi - 2):xi + 3]
    if (wv <= 0).all():
        return "no coverage (chip gap / edge)"
    med = np.median(wgt[wgt > 0])
    if np.median(wv) < 0.35 * med:
        return "low coverage (few exposures)"
    v = img[max(0, yi - 15):yi + 16, max(0, xi - 15):xi + 16]
    if np.nanmax(v) > 1.0:
        return "next to a bright source"
    return "below detection threshold or lost in stack"


def forced_flux(k, oid, ra, de):
    p = os.path.join(WORK, "stamps", f"{oid}_{k['name'].replace(' ', '_')}.npz")
    if not os.path.exists(p):
        return None
    import sep
    from astropy.wcs import WCS
    s = np.load(p)
    img = np.nan_to_num(s["img"]).astype(np.float32)
    wgt = s["wgt"].astype(np.float32)
    w = WCS(fits.Header.fromstring(str(s["wcs"])))
    x, y = w.all_world2pix(ra, de, 0)
    x, y = float(x) - int(s["x0"]), float(y) - int(s["y0"])
    err = np.where(wgt > 0, 1 / np.sqrt(np.where(wgt > 0, wgt, 1)), 1e9).astype(np.float32)
    bkg = sep.Background(img, bw=64, bh=64)
    f, fe, _ = sep.sum_circle(img - bkg.back(), [x], [y], 3.0, err=err)
    apcor = load(f"extract_{oid}.json")["apcor"]
    return float(f[0] * apcor), float(fe[0] * apcor)


CAT_KEYS = ("ra_c", "dec_c", "flux", "fluxerr", "mag", "magerr", "fr", "flag", "a", "b", "epoch_jd")


class Cats(dict):
    """Catalogues loaded on first use (only the columns used here); in --all mode only the observations
    of the current object are kept in memory."""

    def load(self, oid):
        if oid not in self:
            p = os.path.join(WORK, "cat", oid + ".npz")
            if not os.path.exists(p):
                return None
            z = np.load(p)
            if "ra_c" not in z.files:
                return None
            self[oid] = {k: z[k] for k in CAT_KEYS}
        return self[oid]


def main(argv=()):
    """Phase 0: the subset (data/recover.json). --all (phase 1): every processed observation
    (data/recover_all.json)."""
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    all_mode = "--all" in argv
    sub = sorted(inv) if all_mode else load("subset.json")["obs"]
    cats = Cats()
    if not all_mode:                       # phase 0: all subset catalogues at once (as before)
        for oid in sub:
            cats.load(oid)
    K = [k for k in load("known.json")["objects"] if k.get("target")]
    out = []
    for k in K:
        obs = [o for o in sub if o in k["vis_obs"]]
        if not obs:
            continue
        if all_mode:
            for o in list(cats):
                if o not in obs:
                    del cats[o]
        for o in obs:
            cats.load(o)
        R = float(np.clip(1.2 * k["unc3_arcsec"], 1.0, 40.0))
        per = {}
        for oid in obs:
            if oid not in cats:
                per[oid] = dict(status="not processed")
                continue
            c = cats[oid]
            jd = stack_epoch_jd(inv[oid])
            ra, de = pred_at(k, oid, jd)
            i, dx, dy = offsets(c, ra, de, R)
            snr = c["flux"][i] / c["fluxerr"][i]
            keep = snr >= SNR_MIN
            per[oid] = dict(jd=jd, ra=ra, dec=de, idx=i[keep], dx=dx[keep], dy=dy[keep])
        live = {o: v for o, v in per.items() if "idx" in v}
        best = None
        for o, v in live.items():
            for a in range(len(v["idx"])):
                n, members = 1, {o: a}
                for o2, v2 in live.items():
                    if o2 == o or len(v2["idx"]) == 0:
                        continue
                    d = np.hypot(v2["dx"] - v["dx"][a], v2["dy"] - v["dy"][a])
                    if d.min() < TOL:
                        n += 1
                        members[o2] = int(np.argmin(d))
                score = (n, -np.hypot(v["dx"][a], v["dy"][a]))
                if best is None or score > best[0]:
                    best = (score, members)
        rec = dict(name=k["name"], V=k["V"], rate=k["rate_arcsec_h"], unc3=k["unc3_arcsec"], search_radius=R,
                   n_obs=len(obs), stacks={})
        members = best[1] if best and (best[0][0] >= 2 or len(live) == 1) else {}
        if len(live) == 1 and members:
            o, a = next(iter(members.items()))
            if np.hypot(live[o]["dx"][a], live[o]["dy"][a]) > max(0.5, k["unc3_arcsec"]):
                members = {}
        # static check on the members
        for o, a in list(members.items()):
            c = cats[o]
            j = live[o]["idx"][a]
            st, o2 = is_static(cats, o, c["ra_c"][j], c["dec_c"][j], c["epoch_jd"][0])
            if st:
                rec.setdefault("static_rejected", []).append(dict(obs=o, matched_in=o2))
                members.pop(o)
        off = None
        if members:
            off = (float(np.mean([live[o]["dx"][a] for o, a in members.items()])),
                   float(np.mean([live[o]["dy"][a] for o, a in members.items()])))
        rec["offset_arcsec"] = off
        for oid in obs:
            v = per[oid]
            if "idx" not in v:
                rec["stacks"][oid] = v
                continue
            if oid in members:
                a = members[oid]
                j = v["idx"][a]
                c = cats[oid]
                same_mag = (c["fr"] > 0)
                star = (c["flag"] == 0) & (np.abs(c["mag"] - c["mag"][j]) < 0.25) & same_mag
                rec["stacks"][oid] = dict(
                    found=True, jd=v["jd"], ra=float(c["ra_c"][j]), dec=float(c["dec_c"][j]),
                    o_c_arcsec=[round(float(v["dx"][a]), 3), round(float(v["dy"][a]), 3)],
                    mag=round(float(c["mag"][j]), 3), magerr=round(float(c["magerr"][j]), 3),
                    snr=round(float(c["flux"][j] / c["fluxerr"][j]), 1),
                    fr=round(float(c["fr"][j]), 3), fr_median_same_mag=round(float(np.median(c["fr"][star])), 3),
                    a=round(float(c["a"][j]), 3), b=round(float(c["b"][j]), 3), flag=int(c["flag"][j]))
            else:
                ra, de = v["ra"], v["dec"]
                if off is not None:
                    ra += off[0] / 3600 / np.cos(np.radians(de))
                    de += off[1] / 3600
                ff = forced_flux(k, oid, ra, de)
                rec["stacks"][oid] = dict(found=False, jd=v["jd"], reason=loss_reason(k, oid, ra, de, inv, cats),
                                          forced_flux_uJy=ff, n_candidates_in_radius=int(len(v["idx"])))
        rec["n_found"] = sum(1 for s in rec["stacks"].values() if s.get("found"))
        out.append(rec)
        log(f"{k['name']:<11} V={k['V']:5.2f} found {rec['n_found']}/{len(obs)} offset {off}")
    save("recover_all.json" if all_mode else "recover.json", dict(note="O-C = measured minus Horizons(500@-680) at stack epoch, arcsec (dRA*cosDec, dDec). "
                                   "mag: VIS AB, aperture 0.3\" corrected to 1.2\".", objects=out))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
