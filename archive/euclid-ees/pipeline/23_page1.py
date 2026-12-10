"""Assets for the phase-1 part of the web page (euclid-ees/index.html).

  img/p1/<name>_<k>.png   9" cutouts of a showcase set of tracks at each epoch, centred on the track's mean
                          position with one common stretch per track (so they blink)
  data/page1.json         every track (status, position, VIS, rate, distance, NISP), the vetting funnel, null
                          and fake statistics, the known-object table, the density with a literature line

The showcase set is fixed here: the six brightest kept candidates, the two nearest and the two farthest of the
acceleration >= 3 sigma distances, one very slow low-confidence track and one known TNO for comparison.

usage: python3 euclid-ees/pipeline/23_page1.py [--no-images]
"""
import concurrent.futures as cf
import importlib
import json
import os
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from common import DATA, WORK, load, log, save, stack_cutout

ROOT = os.path.dirname(DATA)
IMG = os.path.join(ROOT, "img", "p1")
PA = importlib.import_module("13_page_assets")
HALF = 45
SHOW_KNOWN = "2013 SZ112"
NOTE_ZH = {     # the manual-review notes of phase1_vet_eye.json, in Chinese for the page
    "P1-037": "66206/66209 里检出旁边（不在检出上）有宇宙线痕迹和屏蔽小洞；点源干净地移开",
    "P1-088": "移动途中离一个静止的长条源约 3″；7 个历元都是点源",
    "P1-107": "较暗（S/N 5–7），5 个历元都是点源；约 3.5″ 外有个只在 66237/66239 出现的亮斑（可能是另一个运动天体），不在检出上",
    "P1-117": "暗点源，离一个侧向星系约 1″，每个历元都与它分开",
    "P1-127": "点源从一个星系旁约 2″ 处经过，两者分开",
    "P1-142": "极慢（0.025″/h，11 小时只移 0.28″），规则 1 检验不了；只在最后一个历元离开首历元的孔径（S/N 16、17、9.6、2.7）。低可信度",
    "P1-150": "极慢（0.029″/h），规则 1 检验不了；紧挨一个静止星系，只在最后一个历元离开首历元的孔径。低可信度",
    "P1-180": "极慢（0.026″/h），规则 1 检验不了。低可信度",
    "P1-188": "紧挨一个大而亮的星系，不在衍射芒或鬼像上；干净的点源，逐渐移开",
    "P1-204": "致密源沿一个长条星系的边缘移动；首历元位置之后为空（S/N 0.2、0.3）；只有 3 个历元",
    "P1-346": "亮（VIS 23.6）的未登记运动天体",
    "P1-353": "干净的点源；运动方向少见（PA −8°）",
    "P1-359": "点源与相邻的长条星系分开，并逐渐远离",
    "P1-404": "亮（VIS 23.6）的未登记运动天体",
    "P1-426": "亮（VIS 23.9）的未登记运动天体",
    "P1-447": "较慢（0.044″/h），方向少见（PA −52°）；离开了首历元位置",
    "P1-508": "亮点源（S/N 约 50）穿过一个星系的弥散晕，测光可能略有偏差",
}
SHOW_SLOW = "P1-142"


def nisp_track(nisp, name):
    """Per band, inverse-variance combination over all observations of one track (fluxes in uJy rebuilt from
    S/N and the 3-sigma limit of each observation's combined measurement)."""
    out = {}
    for v in (nisp or {}).get("targets", {}).get(name, {}).values():
        for b, x in v.get("combined", {}).items():
            if x.get("snr") is None or x.get("mag_limit_3sig") is None:
                continue
            sig = 10 ** (-0.4 * (x["mag_limit_3sig"] - 23.9)) / 3
            out.setdefault(b, []).append((x["snr"] * sig, sig))
    res = {}
    for b, L in out.items():
        f = np.array([q[0] for q in L])
        s = np.array([q[1] for q in L])
        w = 1 / s ** 2
        F = float(np.sum(w * f) / np.sum(w))
        S = float(1 / np.sqrt(np.sum(w)))
        res[b] = dict(snr=round(F / S, 1), mag=round(23.9 - 2.5 * np.log10(F), 2) if F > 0 else None, n_obs=len(L))
    return res


def nisp_summary(nisp, P, V):
    """Detection fractions by VIS and colours. Colours are medians of the flux ratio over all tracks in a bin,
    with no S/N cut: cutting on S/N in the NISP band picks upward fluctuations and makes faint bins look red."""
    rows = []
    for t in P["tracks"]:
        st = "known" if t.get("ident") else V[t["name"]]
        if st == "rejected":
            continue
        ns = nisp_track(nisp, t["ident"]["name"] if t.get("ident") else t["name"])
        rows.append((st, float(np.mean(t["mags"])), ns))

    def colour(g):
        out = {}
        for b in "YJH":
            f = [10 ** (-0.4 * (ns[b]["mag"] - vis)) for _, vis, ns in g if b in ns and ns[b]["mag"] is not None]
            out[b] = round(float(2.5 * np.log10(np.median(f))), 2) if f else None     # VIS - band
        return out
    by = []
    for lo, hi in ((23.5, 24.5), (24.5, 25.0), (25.0, 25.5), (25.5, 26.0), (26.0, 26.6)):
        g = [r for r in rows if r[0] == "kept" and lo <= r[1] < hi and r[2]]
        by.append(dict(lo=lo, hi=hi, n=len(g), n_sn5=sum(1 for r in g if max(x["snr"] for x in r[2].values()) >= 5),
                       vis_minus=colour(g)))
    kn = [r for r in rows if r[0] == "known" and r[2]]
    kept = [r for r in rows if r[0] == "kept"]
    return dict(n_kept=len(kept), n_kept_with_data=sum(1 for r in kept if r[2]),
                n_kept_sn5=sum(1 for r in kept if r[2] and max(x["snr"] for x in r[2].values()) >= 5),
                n_known_with_data=len(kn), n_known_sn5=sum(1 for r in kn if max(x["snr"] for x in r[2].values()) >= 5),
                known_vis_minus=colour(kn), by_vis=by, stars_vis_minus={b: round(v["median_vis_minus_band"], 2)
                                                                       for b, v in nisp["band_checks"].items()})


def stamps(t):
    ep = sorted(t["dets"], key=lambda d: d["jd"])
    ra_m = float(np.mean([d["ra"] for d in ep]))
    de_m = float(np.mean([d["dec"] for d in ep]))

    def one(d):
        r = stack_cutout(d["obs"], ra_m, de_m, half=HALF)
        if r is None or r[0].shape != (2 * HALF + 1, 2 * HALF + 1):
            return None
        img, x0, y0, hdr, xf, yf = r
        w = WCS(fits.Header.fromstring(hdr))
        px, py = w.all_world2pix(d["ra"], d["dec"], 0)
        return img, round(float(px) - x0, 2), round(float(py) - y0, 2)
    with cf.ThreadPoolExecutor(8) as ex:
        cuts = list(ex.map(one, ep))
    good = [c[0] for c in cuts if c is not None]
    allv = np.concatenate([c.ravel() for c in good])
    med = np.median(allv)
    sig = 1.4826 * np.median(np.abs(allv - med))
    lo, hi = med - 2 * sig, med + 25 * sig
    out = []
    for k, (d, c) in enumerate(zip(ep, cuts)):
        if c is None:
            continue
        fn = f"{t['name'].replace(' ', '_')}_{k}.png"
        PA.to_png(c[0][::-1], lo, hi, os.path.join(IMG, fn))
        out.append(dict(obs=d["obs"], jd=d["jd"], mag=d["mag"], px=c[1], py=c[2], img=f"img/p1/{fn}"))
    return dict(epochs=out, stamp_px=2 * HALF + 1, compass=PA.compass(ep[0]["obs"]))


def main(argv):
    os.makedirs(IMG, exist_ok=True)
    P = load("phase1_tracks.json")
    R = load("phase1.json")
    V = {r["name"]: r for r in load("phase1_vet.json")["tracks"]}
    S = {r["name"]: r for r in load("single_phase1.json")["tracks"]}
    D = load("density.json")
    nisp = load("nisp_phase1.json") if os.path.exists(os.path.join(DATA, "nisp_phase1.json")) else None
    rec = load("recover_all.json")["objects"]

    tracks = []
    for t in P["tracks"]:
        v = V[t["name"]]
        st = "known" if t.get("ident") else v["verdict"]
        d0 = min(t["dets"], key=lambda d: d["jd"])
        row = dict(name=t["name"], st=st, tier=t["tier"], ra=round(d0["ra"], 5), dec=round(d0["dec"], 5),
                   mjd=round(d0["jd"] - 2400000.5, 4), n=len(t["dets"]), vis=round(float(np.mean(t["mags"])), 2),
                   rate=t["rate"], pa=t["pa"], arc_h=round((max(d["jd"] for d in t["dets"]) - d0["jd"]) * 24, 1))
        if t.get("ident"):
            row["ident"] = t["ident"]["name"]
        if t.get("tentative_ident"):
            row["maybe"] = t["tentative_ident"]["name"]
        if v.get("reasons"):
            row["why"] = v["reasons"]
        sg = S.get(t["name"])
        if sg and sg["fit"].get("status") == "ok" and sg["fit"].get("dist"):
            dd = sg["fit"]["dist"]
            row["dist"] = [dd.get("au"), dd.get("lo"), dd.get("hi"), dd.get("k_sig")]
            row["nexp"] = sg["fit"]["n"]
            if sg.get("horizons_delta_au"):
                row["dist_true"] = round(sg["horizons_delta_au"], 2)
        ns = nisp_track(nisp, t["ident"]["name"] if t.get("ident") else t["name"])   # known: labelled by name
        if ns:
            row["nisp"] = {b: [x["snr"], x["mag"]] for b, x in ns.items()}
        ey = v.get("eye", {}).get("why", "")
        if ey and not ey.startswith("point-like in every epoch"):
            row["note"] = NOTE_ZH.get(t["name"], ey)
        tracks.append(row)

    kept = sorted([t for t in tracks if t["st"] == "kept"], key=lambda t: t["vis"])
    d3 = sorted([t for t in kept if t.get("dist") and (t["dist"][3] or 0) >= 3], key=lambda t: t["dist"][0])
    show = [t["name"] for t in kept[:6]] + [t["name"] for t in d3[:2]] + [t["name"] for t in d3[-2:]] + [SHOW_SLOW]
    show += [t["name"] for t in tracks if t.get("ident") == SHOW_KNOWN]
    byname = {t["name"]: t for t in P["tracks"]}
    cache = os.path.join(WORK, "page1_showcase.json")        # stamps are fetched over HTTP once
    showcase = json.load(open(cache)) if os.path.exists(cache) else []
    if [a["name"] for a in showcase] != show or not all(os.path.exists(os.path.join(ROOT, e["img"]))
                                                        for a in showcase for e in a["epochs"]):
        showcase = []
        for n in show:
            if "--no-images" in argv:
                break
            a = stamps(byname[n])
            a["name"] = n
            showcase.append(a)
            log("stamps", n, len(a["epochs"]))
        if showcase:
            json.dump(showcase, open(cache, "w"))

    known = []
    linked = {t["ident"]: t["name"] for t in tracks if t.get("ident")}
    for o in rec:
        st = [x for x in o["stacks"].values() if x.get("status") != "not processed"]
        f = [x for x in st if x.get("found")]
        oc = np.mean([x["o_c_arcsec"] for x in f], axis=0) if f else [None, None]
        known.append(dict(name=o["name"], V=o["V"], unc3=round(o["unc3"], 1), n_cov=len(st), n_found=len(f),
                          track=linked.get(o["name"]), oc=[round(float(q), 2) for q in oc] if f else None))
    why_lost = {"2013 RV157": "只被 1 张叠加图覆盖", "2001 QO297": "只被 1 张叠加图覆盖", "2013 RH156": "只被 2 张覆盖",
                "2015 VS207": "3 个历元压在衍射芒上，星表漏检", "2003 QN91": "3 个历元 wrel < 0.5（D13）",
                "2013 RT158": "2 个历元 wrel < 0.5（D13）", "2005 PU21": "3 个历元 wrel < 0.5，另有混合（D13）"}
    for k in known:
        if not k["track"]:
            k["why"] = why_lost.get(k["name"], "")

    dens = D["density"]
    cf_ = dens["combined_completeness"]
    lit = [dict(m=m, n=round(10 ** (0.65 * (m - 0.4 - 23.42)), 3), lo=round(10 ** (0.65 * (m - 0.6 - 23.42)), 3),
                hi=round(10 ** (0.65 * (m - 0.2 - 23.42)), 3)) for m in np.arange(23.0, 27.01, 0.25).round(2).tolist()]
    out = dict(
        note="Phase-1 numbers for the page; see PHASE1_REPORT.md. All candidates unconfirmed.",
        summary=dict(n_obs=149, n_processed=R["processing"]["n_processed"], area=R["search"]["area3"],
                     n_tracks=len(tracks), n_known=sum(1 for t in tracks if t["st"] == "known"),
                     n_kept=len(kept), n_rejected=sum(1 for t in tracks if t["st"] == "rejected"),
                     rejected_by_rule=R["rejected_by_rule"], rule3_literal=R["rule3_literal_would_reject"],
                     m50=R["depth"]["m50_mean"], m50_std=R["depth"]["m50_std"],
                     null=R["search"]["null"], null_by_tier={k: v for k, v in R["null_by_tier"].items() if k != "mags"},
                     fakes={k: v for k, v in R["fakes"].items()}, n_dist3=len(d3),
                     dist3_range=[d3[0]["dist"][0], d3[-1]["dist"][0]] if d3 else None,
                     dist3_median=float(np.median([t["dist"][0] for t in d3])) if d3 else None,
                     single=dict(k_pull_chi2=R["single"]["summary"]["k_pull_chi2"],
                                 k_pull_pval=R["single"]["summary"]["k_pull_pval"],
                                 n_known=len(R["single"]["known"]), A1=R["single"]["error_model"]["A1_mas"],
                                 B1=R["single"]["error_model"]["B1_mas"]),
                     itf=R["itf"], nisp=nisp_summary(nisp, P, {k: v["verdict"] for k, v in V.items()}) if nisp else None),
        tracks=tracks, showcase=showcase, known=known,
        density=dict(area=dens["area_deg2_ge3"], factor=cf_, rows=[dict(m=r["m"], n=r["n_raw"], v=r["per_deg2_final"],
                                                                       e=r["err_final"]) for r in dens["all"] if r["per_deg2_final"]],
                     lit=lit, vet=dens["vetting_completeness"]["value"], wrel=dens["wrel_completeness"]["value"]))
    save("page1.json", out)
    log("page1.json:", len(tracks), "tracks,", len(showcase), "showcase")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
