"""Test identical short-arc fitting on the two known DECam pilot targets."""
import argparse
from pathlib import Path
import json

import numpy as np
from astropy.coordinates import solar_system_ephemeris
from astropy.time import Time

from orbit import horizons, model, propagate


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--orbit", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.cache.mkdir(parents=True, exist_ok=True)
    dates = Time(["2020-10-16T11:00:00"], scale="utc")
    results = {}
    with solar_system_ephemeris.set(str(a.kernel)):
        for name, designation in [("P1-570","2013 SE106"), ("P1-592","2015 RN280")]:
            r, _, meta = model(name, False, "2023-12-31T01:33:00", a.cache)
            rv, _, _, states, chi, _, _ = zip(*r)
            sky = propagate(states, meta["t0_tdb"], dates)[:,0]
            rows = horizons(dict(COMMAND=f"'DES={designation};'", CENTER="'568'",
                                 EPHEM_TYPE="'OBSERVER'", TLIST=f"'{dates.utc.jd[0]:.9f}'",
                                 TIME_TYPE="'UT'", QUANTITIES="'1,36,37'", ANG_FORMAT="'DEG'",
                                 CSV_FORMAT="'YES'", EXTRA_PREC="'YES'"), a.cache,
                            f"reference-{name}")
            truth = np.array([float(x) for x in rows[0][3:5]])
            offsets = (sky-truth)*[3600*np.cos(np.deg2rad(truth[1])),3600]
            near = int(np.argmin(np.linalg.norm(offsets,axis=1)))
            zero = int(np.argmin(abs(np.array(rv))))
            results[name] = dict(designation=designation, horizon_radec=truth.tolist(),
                                 best_offset_en_arcsec=offsets[near].tolist(),
                                 best_rv_au_day=rv[near], nominal_offset_en_arcsec=offsets[zero].tolist(),
                                 best_chi2=chi[near], nominal_chi2=chi[zero],
                                 bound_rv_range_au_day=[min(rv),max(rv)],
                                 raw_horizons_row=rows[0])
        d = json.loads(a.orbit.read_text())
        e = Time(["2019-10-02T06:00:00","2019-10-16T11:00:00","2021-10-16T11:00:00"],scale="utc")
        xy = propagate(d["state"],d["t0_tdb"],e)
        i=d["nominal_index"]
        results["other_epochs"] = [dict(utc=t.isot, profile_min_deg=y.min(0).tolist(),
                                        profile_max_deg=y.max(0).tolist(), nominal_deg=y[i].tolist())
                                   for t,y in zip(e,xy.transpose(1,0,2))]
    a.out.write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    main()
