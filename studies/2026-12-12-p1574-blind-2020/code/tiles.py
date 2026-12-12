"""Tile the 2020 search footprint (geometry only; reads the archived bound-orbit profile at the reference time)."""
import csv
import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
STUDY = Path(__file__).resolve().parents[1]
CFG = json.loads((STUDY / "config/config.json").read_text())


def main():
    o = json.loads((REPO / "archive/euclid-ees/subaru/results/orbit.json").read_text())
    j = o["grid_dates_utc"].index(CFG["reference_utc"].replace("Z", "") + (".000" if "." not in CFG["reference_utc"] else ""))
    p = np.array(o["profile_radec_deg"])[:, j]
    ra0, dec0 = p.mean(0)
    xy = np.c_[(p[:, 0] - ra0) * np.cos(np.deg2rad(dec0)), p[:, 1] - dec0] * 3600  # arcsec, E/N
    u = np.linalg.svd(xy - xy.mean(0))[2][0]  # along-track unit vector
    w = np.array([-u[1], u[0]])
    s, c = xy @ u, xy @ w
    g = CFG["footprint"]
    s_lo, s_hi = s.min() - g["end_extension_arcsec"] - g["along_buffer_arcsec"], s.max() + g["end_extension_arcsec"] + g["along_buffer_arcsec"]
    step = 2 * g["tile_half_arcsec"] - g["overlap_arcsec"]
    n_along = int(np.ceil((s_hi - s_lo) / step))
    order = np.argsort(s)
    rows = []
    for k in range(n_along):
        sk = s_lo + (k + .5) * (s_hi - s_lo) / n_along
        ck = float(np.interp(sk, s[order], c[order]))  # follow the curve's offset
        for side in g["cross_offsets_arcsec"]:
            e, n = sk * u + (ck + side) * w
            rows.append(dict(tile=f"b{k:02d}{'s' if side < 0 else 'n'}",
                             ra_deg=f"{ra0 + e / 3600 / np.cos(np.deg2rad(dec0)):.6f}", dec_deg=f"{dec0 + n / 3600:.6f}",
                             halfwidth_arcsec=g["tile_half_arcsec"], halfheight_arcsec=g["tile_half_arcsec"]))
    out = STUDY / "config/tiles.csv"
    with out.open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(rows[0]))
        wr.writeheader()
        wr.writerows(rows)
    corridor = dict(center_radec_deg=[ra0, dec0], along_unit_en=u.tolist(), cross_unit_en=w.tolist(),
                    along_range_arcsec=[float(s.min()), float(s.max())],
                    centerline_s_c_arcsec=np.c_[s[order], c[order]][::10].tolist())
    (STUDY / "config/corridor.json").write_text(json.dumps(corridor, indent=1) + "\n")
    print(len(rows), "tiles; along", s_lo, s_hi, "step", step)


if __name__ == "__main__":
    main()
