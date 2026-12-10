"""Phase 1, P3: collect the tile results into one frozen track list (PHASE1_PLAN.md sections 5-6).

* Tracks from all data/tiles/tile_NN.json. A track belongs to the tile of its earliest detection, but a
  track near a tile edge can be found by both neighbours with different detection sets: tracks that share
  >= 2 detections (same observation, same catalogue row) are merged, keeping the one with more detections
  (then tier 1 over tier 2, then the better chi2 probability).
* Tile tracks index each detection in the tile's RA-window selection of the catalogue; these rows are
  converted to full-catalogue rows first (D11), then each detection gets its catalogue values (position,
  VIS mag, S/N, fr) so later steps do not need the tile data.
* Null tests, fake efficiency and areas are summed over the tiles.

This file is written and committed BEFORE any image of an unidentified track is looked at (blind reveal).

usage: python3 euclid-ees/pipeline/18_collect.py
Output: data/phase1_tracks.json
"""
import glob
import importlib
import json
import os
import sys

import numpy as np

from common import DATA, WORK, load, log, save

NULL_SHIFTS = ("150", "300", "450", "600")
TILES = importlib.import_module("15_tiles")


def global_rows(tracks, T):
    """Tile tracks index detections in the tile's RA-window selection of each catalogue (15_tiles.load_tile),
    not in the full catalogue (D11): convert to full-catalogue rows (kept as "i"; the tile index as "i_tile")."""
    win = {tile["tile"]: (tile["ra_a"], tile["ra_b"]) for tile in T}
    rows = {}
    for t in tracks:
        a, b = win[t["tile"]]
        for d in t["dets"]:
            key = (t["tile"], d["obs"])
            if key not in rows:
                ra = np.load(os.path.join(WORK, "cat", d["obs"] + ".npz"))["ra_c"]
                rows[key] = np.nonzero((ra >= a - TILES.MARGIN) & (ra < b + TILES.MARGIN))[0]
            d["i_tile"] = d["i"]
            d["i"] = int(rows[key][d["i_tile"]])


def det_info(tracks):
    by_obs = {}
    for t in tracks:
        for d in t["dets"]:
            by_obs.setdefault(d["obs"], []).append(d)
    for oid, ds in by_obs.items():
        c = np.load(os.path.join(WORK, "cat", oid + ".npz"))
        cols = {k: c[k] for k in ("ra_c", "dec_c", "mag", "magerr", "flux", "fluxerr", "fr", "flag")}
        jd = float(c["epoch_jd"][0])
        for d in ds:
            i = d["i"]
            d.update(jd=jd, ra=float(cols["ra_c"][i]), dec=float(cols["dec_c"][i]), mag=round(float(cols["mag"][i]), 3),
                     magerr=round(float(cols["magerr"][i]), 3),
                     snr=round(float(cols["flux"][i] / cols["fluxerr"][i]), 2), fr=round(float(cols["fr"][i]), 3),
                     flag=int(cols["flag"][i]))


def merge(tracks):
    def key(t):
        return (len(t["dets"]), -t["tier"], t.get("pval") or 0)
    order = sorted(range(len(tracks)), key=lambda j: key(tracks[j]), reverse=True)
    kept, owner = [], {}
    for j in order:
        t = tracks[j]
        ds = {(d["obs"], d["i"]) for d in t["dets"]}
        hits = {}
        for d in ds:
            if d in owner:
                hits[owner[d]] = hits.get(owner[d], 0) + 1
        dup = [k for k, n in hits.items() if n >= 2]
        if dup:
            kept[dup[0]].setdefault("merged_from_tiles", []).append(t["tile"])
            continue
        for d in ds:
            owner.setdefault(d, len(kept))
        kept.append(t)
    return kept


def horizons_motion(k, jd):
    """Rate ("/h) and position angle (deg) of a known body at jd from its Euclid-centred Horizons track."""
    tr = k.get("track")
    if not tr:
        return None, None
    j, ra, de = np.array(tr["jd"]), np.array(tr["ra"]), np.array(tr["dec"])
    i = int(np.clip(np.searchsorted(j, jd), 1, len(j) - 1))
    dx = (ra[i] - ra[i - 1]) * np.cos(np.radians(de[i])) * 3600
    dy = (de[i] - de[i - 1]) * 3600
    dt = (j[i] - j[i - 1]) * 24
    return float(np.hypot(dx, dy) / dt), float(np.degrees(np.arctan2(dx, dy)) % 360)


def recheck_ident(tracks, K):
    """DECISIONS D10. A known.json identification is secure only if the body's 3-sigma uncertainty is
    <= 60" (D1), the separation is within max(1", 1.2 unc3), and rate and direction agree with the
    Horizons track (rate within 50% + 0.05"/h, position angle within 30 deg). Bodies with unc3 > 60"
    (lost or poorly known orbits) give at most a TENTATIVE link: the track stays unidentified and goes
    through vetting like any other. Demoted tracks are then checked against SkyBoT."""
    Kn = {k["name"]: k for k in K}
    demoted = []
    for t in tracks:
        idt = t.get("ident")
        if not idt or idt.get("source") != "known.json":
            continue
        k = Kn[idt["name"]]
        d0 = min(t["dets"], key=lambda d: d["jd"])
        v, pa = horizons_motion(k, d0["jd"])
        dpa = abs((t["pa"] - pa + 180) % 360 - 180) if pa is not None else None
        rate_ok = v is not None and abs(v - t["rate"]) <= 0.5 * max(v, t["rate"]) + 0.05
        pa_ok = dpa is not None and dpa <= 30
        unc = k.get("unc3_arcsec")
        good_orbit = unc is not None and unc <= 60
        idt.update(horizons_rate=None if v is None else round(v, 3), horizons_pa=None if pa is None else round(pa, 1),
                   dpa_deg=None if dpa is None else round(dpa, 1), unc3_arcsec=unc)
        if good_orbit and rate_ok and pa_ok and idt["sep_arcsec"] <= max(1.0, 1.2 * unc):
            idt["secure"] = True
            continue
        t["tentative_ident"] = dict(idt, secure=False,
                                    why=("orbit uncertainty > 60\"" if not good_orbit else "") +
                                        ("; rate differs" if not rate_ok else "") + ("; direction differs" if not pa_ok else ""),
                                    motion_consistent=bool(rate_ok and pa_ok))
        t["ident"] = None
        demoted.append(t)
    return demoted


def skybot_recheck(tracks):
    T15 = importlib.import_module("15_tiles")
    for t in tracks:
        d0 = min(t["dets"], key=lambda d: d["jd"])
        try:
            rows = T15.skybot_cone(d0["ra"], d0["dec"], d0["jd"])
        except Exception as e:  # noqa: BLE001
            t["skybot_error"] = str(e)[:200]
            continue
        best = None
        for r in rows:
            sep = np.hypot((d0["ra"] - r["ra"]) * np.cos(np.radians(d0["dec"])), d0["dec"] - r["dec"]) * 3600
            rr = np.hypot(float(r["dRA(arcsec/h)"]), float(r["dDEC(arcsec/h)"]))
            if abs(rr - t["rate"]) > 0.5 * max(rr, t["rate"]) + 0.05:
                continue
            if sep < 90 and (best is None or sep < best[0]):
                best = (sep, r, rr)
        t["skybot_n_in_5arcmin"] = len(rows)
        if best:
            t["ident_skybot_geocentric"] = dict(name=best[1]["Name"], cls=best[1]["Class"], V=best[1]["Mv"],
                                                rate=round(float(best[2]), 3), sep_arcsec=round(float(best[0]), 1))


def main():
    files = sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json")))
    T = [json.load(open(f)) for f in files]
    T = [t for t in T if not t.get("skipped")]
    log(len(files), "tile files,", len(T), "searched")
    tracks = [t for tile in T for t in tile.get("tracks", [])]
    n_raw = len(tracks)
    global_rows(tracks, T)
    tracks = merge(tracks)
    det_info(tracks)
    demoted = recheck_ident(tracks, load("known.json")["objects"])
    log(len(demoted), "known.json identifications demoted to tentative (D10):",
        [(t["tentative_ident"]["name"], t["tentative_ident"]["why"]) for t in demoted])
    skybot_recheck(demoted)
    tracks.sort(key=lambda t: (t["earliest"][0], t["earliest"][1]))
    for n, t in enumerate(tracks):
        t["name"] = f"P1-{n + 1:03d}"
        t["status"] = "identified" if t.get("ident") else "unidentified"
    area = {k: round(sum(t["area_core"][k] for t in T), 3) for k in ("1", "2", "3", "4")}
    null = {sh: [x for t in T for x in t["null"][sh]] for sh in NULL_SHIFTS}
    fakes = [f for t in T for f in t["fakes"]]
    elig = [f for f in fakes if f["n_det"] >= 3]
    found = [f for f in elig if f["found_tier"]]
    summary = dict(
        tiles_searched=len(T), tracks_before_merge=n_raw, tracks=len(tracks), ident_demoted_D10=len(demoted),
        tier1=sum(1 for t in tracks if t["tier"] == 1), tier2=sum(1 for t in tracks if t["tier"] == 2),
        identified=sum(1 for t in tracks if t.get("ident")),
        unidentified=sum(1 for t in tracks if not t.get("ident")),
        area_deg2_by_min_stacks=area,
        null_false_tracks={sh: len(v) for sh, v in null.items()},
        null_rate_per_deg2=round(float(np.mean([len(v) for v in null.values()]) / max(area["3"], 1e-9)), 3),
        fakes=len(fakes), fakes_eligible=len(elig), fakes_found=len(found),
        fake_efficiency=round(len(found) / max(len(elig), 1), 4),
        fake_mixed_tracks=sum(t.get("fake_mixed_tracks", 0) for t in T))
    log(summary)
    save("phase1_tracks.json", dict(
        note="Frozen before any image of an unidentified track was inspected (PHASE1_PLAN 6). "
             "Detections: catalogue values of the stack (ra/dec on the Gaia frame, VIS AB mag).",
        summary=summary, tracks=tracks, null=null))


if __name__ == "__main__":
    sys.exit(main())
