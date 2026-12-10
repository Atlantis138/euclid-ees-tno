"""Phase 1, P3: collect the tile results into one frozen track list (PHASE1_PLAN.md sections 5-6).

* Tracks from all data/tiles/tile_NN.json. A track belongs to the tile of its earliest detection, but a
  track near a tile edge can be found by both neighbours with different detection sets: tracks that share
  >= 2 detections (same observation, same catalogue row) are merged, keeping the one with more detections
  (then tier 1 over tier 2, then the better chi2 probability).
* Each detection gets its catalogue values (position, VIS mag, S/N, fr) so later steps do not need the
  tile data.
* Null tests, fake efficiency and areas are summed over the tiles.

This file is written and committed BEFORE any image of an unidentified track is looked at (blind reveal).

usage: python3 euclid-ees/pipeline/18_collect.py
Output: data/phase1_tracks.json
"""
import glob
import json
import os
import sys

import numpy as np

from common import DATA, WORK, load, log, save

NULL_SHIFTS = ("150", "300", "450", "600")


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


def main():
    files = sorted(glob.glob(os.path.join(DATA, "tiles", "tile_*.json")))
    T = [json.load(open(f)) for f in files]
    T = [t for t in T if not t.get("skipped")]
    log(len(files), "tile files,", len(T), "searched")
    tracks = [t for tile in T for t in tile.get("tracks", [])]
    n_raw = len(tracks)
    tracks = merge(tracks)
    det_info(tracks)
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
        tiles_searched=len(T), tracks_before_merge=n_raw, tracks=len(tracks),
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
