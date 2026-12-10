"""Phase 1, P6: comparison with MPC unlinked observations (PHASE1_PLAN.md section 7).

The MPC Isolated Tracklet File (ITF; work/mpc/itf.txt.gz, downloaded from minorplanetcenter.net) holds
observations not yet linked to any known object. Lines dated 2023-12-20 .. 2024-01-05 are grouped into
tracklets (same temporary designation and observatory). A track matches a tracklet when, at the tracklet's
mean time, the track's linear prediction lies within 2' of the tracklet's mean position and the two rates
agree within 50% (the 2' window absorbs the Euclid-Earth parallax, about 1' at 30 AU).

usage: python3 euclid-ees/pipeline/20_mpc.py
Output: data/mpc_itf.json
"""
import os
import sys

import numpy as np

from common import WORK, load, log, save

WIN = ("2023 12 20", "2024 01 05")
BOX = dict(ra0=5.0, ra1=14.8, dec0=1.5, dec1=7.0)


def julian_day(y, m):
    """JD at 0h UTC on the first day of month m of year y (Gregorian)."""
    a = (14 - m) // 12
    yy, mm = y + 4800 - a, m + 12 * a - 3
    return 1 + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045 - 0.5


def parse(path):
    rows = []
    for line in open(path, encoding="ascii", errors="replace"):
        if len(line) < 80 or line[14] in "s":
            continue
        try:
            y, mo, d = int(line[15:19]), int(line[20:22]), float(line[23:32])
            h, m, s = float(line[32:34]), float(line[35:37]), float(line[38:44])
            sg = -1 if line[44] == "-" else 1
            dd, dm, ds = float(line[45:47]), float(line[48:50]), float(line[51:56])
        except ValueError:
            continue
        jd = julian_day(y, mo) + d - 1
        rows.append(dict(desig=line[5:12].strip(), code=line[77:80], jd=jd, ra=(h + m / 60 + s / 3600) * 15,
                         dec=sg * (dd + dm / 60 + ds / 3600), mag=line[65:70].strip(), band=line[70:71]))
    return rows


def tracklets(rows):
    g = {}
    for r in rows:
        g.setdefault((r["desig"], r["code"]), []).append(r)
    out = []
    for (desig, code), rs in g.items():
        rs.sort(key=lambda r: r["jd"])
        jd = np.array([r["jd"] for r in rs])
        ra = np.array([r["ra"] for r in rs])
        de = np.array([r["dec"] for r in rs])
        rate = None
        if len(rs) >= 2 and jd[-1] - jd[0] > 0.005:
            dx = (ra[-1] - ra[0]) * np.cos(np.radians(de.mean())) * 3600
            dy = (de[-1] - de[0]) * 3600
            rate = float(np.hypot(dx, dy) / ((jd[-1] - jd[0]) * 24))
        out.append(dict(desig=desig, code=code, n=len(rs), jd=float(jd.mean()), ra=float(ra.mean()), dec=float(de.mean()),
                        rate=rate, mags=[r["mag"] + r["band"] for r in rs]))
    return out


def main():
    src = os.path.join(WORK, "mpc", "itf_window.txt")
    rows = parse(src)          # itf_window.txt already holds only the window (see PHASE1_REPORT)
    T = tracklets(rows)
    inbox = [t for t in T if BOX["ra0"] <= t["ra"] <= BOX["ra1"] and BOX["dec0"] <= t["dec"] <= BOX["dec1"]]
    log(len(rows), "ITF lines in the window,", len(T), "tracklets,", len(inbox), "inside the EES strip box")
    P = load("phase1_tracks.json")
    res = []
    for t in P["tracks"]:
        d = sorted(t["dets"], key=lambda d: d["jd"])
        jd = np.array([x["jd"] for x in d])
        ra = np.array([x["ra"] for x in d])
        de = np.array([x["dec"] for x in d])
        pr = np.polyfit(jd - jd[0], ra, 1)
        pd = np.polyfit(jd - jd[0], de, 1)
        hits = []
        for q in inbox:
            r_ = np.polyval(pr, q["jd"] - jd[0])
            d_ = np.polyval(pd, q["jd"] - jd[0])
            sep = np.hypot((q["ra"] - r_) * np.cos(np.radians(d_)), q["dec"] - d_) * 3600
            if sep > 120:
                continue
            rate_ok = q["rate"] is None or abs(q["rate"] - t["rate"]) <= 0.5 * t["rate"]
            hits.append(dict(q, sep_arcsec=round(float(sep), 1), rate_ok=bool(rate_ok)))
        res.append(dict(name=t["name"], ident=(t.get("ident") or {}).get("name"), n_itf=len(hits),
                        matches=[h for h in hits if h["rate_ok"]], near=hits))
        if hits:
            log(t["name"], len(hits), "ITF tracklets within 2'", [(h["desig"], h["code"], h["sep_arcsec"], h["rate"]) for h in hits])
    save("mpc_itf.json", dict(note="MPC ITF (unlinked) tracklets 2023-12-20..2024-01-05 within 2' of each track's "
                                   "linear prediction; 'matches' also agree in rate within 50%.",
                              n_lines=len(rows), n_tracklets=len(T), n_in_strip=len(inbox),
                              strip_tracklets=inbox, tracks=res))


if __name__ == "__main__":
    sys.exit(main())
