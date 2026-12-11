"""POST HOC (declared in PROTOCOL amendment 1): offset of ITF tracklet H200024 (2019-11-01, T09)
from the nominal predictions of the archived 2020-2023 (frozen), 2016-2023 (project-quoted) and
2004-2023 (Codex) orbit states. Nominal positions only; no refit."""
import argparse, json, sys
from pathlib import Path
import numpy as np
from astropy.time import Time
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import precheck
from precheck import frozen, offset_en, REPO

FITS = {
    "frozen 2020-2023": "archive/euclid-ees/subaru/validation/results/frozen_orbit.json",
    "2016-2023 (project-quoted, R-02)": "archive/euclid-ees/subaru/des/results/joint/refit_state_source.json",
    "2004-2023 (Codex, not claimed)": "archive/euclid-ees/subaru/des/results/cfht/fit-joint/refit.json",
}
SRC_T0 = "archive/euclid-ees/subaru/des/results/joint/refit_state_source.json"

def main():
    p = argparse.ArgumentParser(); p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--out", type=Path, default=HERE.parent / "results"); a = p.parse_args()
    itf = json.loads((a.out / "itf.json").read_text())
    obs = [o for t in itf["tracklets_in_ellipse"] if t["key"] == "H200024" for o in t["obs"]]
    times = Time([o["mjd"] for o in obs], format="mjd", scale="utc")
    t0_default = json.loads((REPO / SRC_T0).read_text())["t0_tdb"]
    rows = {}
    for name, f in FITS.items():
        d = json.loads((REPO / f).read_text())
        t0 = d.get("t0_tdb", t0_default)
        snap = dict(t0_tdb=t0, symmetric_states=[d["state"]] * 13, alternatives={})
        pos, _, _ = frozen.project(snap, a.kernel, times, "subaru", alternatives=False)
        offs = [offset_en(o["ra"], o["dec"], *p_).tolist() for o, p_ in zip(obs, pos)]
        rows[name] = dict(source=f, t0_tdb=t0, t0_source="file" if "t0_tdb" in d else SRC_T0,
                          offsets_en_arcsec=offs,
                          mean_offset_en_arcsec=np.mean(offs, axis=0).tolist(),
                          mean_sep_arcsec=float(np.hypot(*np.mean(offs, axis=0))))
        print(name, "mean offset (E,N) arcsec", np.round(np.mean(offs, axis=0), 2), "sep", round(rows[name]["mean_sep_arcsec"], 2))
    (a.out / "posthoc_tracklet_H200024.json").write_text(json.dumps(dict(label="POST HOC", observatory="T09",
        observations=[o["line"] for o in obs], fits=rows), indent=2) + "\n")

if __name__ == "__main__":
    main()
