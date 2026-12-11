"""Build the supplementary data package for the P1-574 research brief (brief/supplement/).

Reads only files already in the repository (archive/euclid-ees/ and the identity pre-check study).
The one computed product is subaru2020_visit_predictions.csv: positions of P1-574 at each
Subaru HSC visit, propagated from the archived 2016-2023 state with the archived propagation
code (unmodified copies in studies/2026-12-11-p1574-identity-precheck/code/). As a check, the
same call reproduces the archived Subaru calculated-minus-measured residuals.

Usage: python brief/code/make_supplement.py --kernel $WORK/kernels/de440s.bsp
"""
import argparse
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from astropy import units as u
from astropy.time import Time

REPO = Path(__file__).resolve().parents[2]
A = REPO / "archive/euclid-ees"
STUDY = REPO / "studies/2026-12-11-p1574-identity-precheck"
OUT = REPO / "brief/supplement"
sys.path.insert(0, str(STUDY / "code"))
import frozen  # noqa: E402  (unmodified archived copy)

FILES = dict(
    single=A / "data/single_phase1.json",
    decam=A / "data/decam_pilot.json",
    euclid_stacks=REPO / "site/data/p1574_euclid.json",
    joint=A / "subaru/des/results/joint/refit.json",
    joint_state=A / "subaru/des/results/joint/refit_state_source.json",
    alt=A / "subaru/des/results/cfht/fit-joint/refit.json",
    frozen_oct14=A / "subaru/validation/results/frozen_orbit.json",
    frozen_des=A / "subaru/des/results/frozen_orbit.json",
    linked=A / "subaru/results/linked_orbit.json",
    visits=A / "subaru/results/visits.csv",
    des_obs=A / "subaru/des/results/observations.csv",
    itf=STUDY / "results/itf.json",
    posthoc=STUDY / "results/posthoc_tracklet_H200024.json",
    headers=STUDY / "results/subaru2020_headers.json",
)


def rel(p):
    return str(Path(p).relative_to(REPO))


def load(key):
    return json.loads(FILES[key].read_text())


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def offset_en(ra, dec, ra0, dec0):
    return np.array([((ra - ra0 + 180) % 360 - 180) * np.cos(np.deg2rad(dec0)) * 3600, (dec - dec0) * 3600])


def astrometry():
    rows = []
    single = load("single")
    m = single["error_model"]
    track = next(t for t in single["tracks"] if t["name"] == "P1-574")
    for p in sorted((p for p in track["points"] if p.get("used")), key=lambda p: p["jd"]):
        sig = np.sqrt((m["A1_mas"] / 1000 / p["snr"])**2 + (m["B1_mas"] / 1000)**2
                      + p["ref_rms"]**2 / max(p["nref"] - 3, 1))
        rows.append(dict(utc=Time(p["jd"], format="jd", scale="utc").isot, observatory="Euclid (L2)",
                         instrument="VIS single exposure (DET)", ra_deg=p["ra"], dec_deg=p["dec"],
                         sigma_arcsec=round(float(sig), 4), mag="", band="", snr=round(p["snr"], 1),
                         exposure_id=f"obs {p['obs']}; {p['file']}", status="used in all fits",
                         note="UTC is mid-exposure; sigma per axis, plus 0.010 arcsec shared within each observation",
                         source=rel(FILES["single"])))
    pk = load("decam")["targets"]["P1-574"]["peak"]
    rows.append(dict(utc="2023-12-31T01:33:00", observatory="CTIO (W84)", instrument="DECam r+i stack",
                     ra_deg=pk["ra"], dec_deg=pk["dec"],
                     sigma_arcsec=round(float(np.hypot(pk["pos_err_arcsec"], 0.05)), 4),
                     mag=round(pk["r_mag"], 2), band="r (i scaled with r-i=0.25)", snr=round(pk["snr"], 1),
                     exposure_id="NOIRLab 2022B-926258, r 4x120s + i 4x120s, 01:20-01:46 UT",
                     status="used in all fits; exploratory, not pre-registered",
                     note="time is the midpoint of the stack; 01:20 and 01:46 tried as alternatives",
                     source=rel(FILES["decam"])))
    joint = load("joint")["observations"]
    alt = load("alt")["observations"]
    for o in alt:
        in_main = any(j["utc"] == o["utc"] for j in joint)
        site = o["site"]
        if site == "subaru":
            inst, obs, band, mag = "HSC r2 (difference stack)", "Subaru (T09)", "r2 (AB)", o["mag_ab"]
            held = "holdout" in o["source"]
            status = ("pre-registered hold-out, then used in fits" if held else "found in search, used in fits")
            exp = (f"{o['source']}" + (f"; {o['visits']} visits" if "visits" in o else ""))
            note = "sigma per axis; plus 0.04 arcsec shared across the four nights"
        elif site == "decam":
            inst, obs, band, mag = "DECam (DES)", "CTIO (W84)", "r-equivalent", o.get("mag_ab_r_equiv", "")
            status = "used in 2016-2023 and 2004-2023 fits"
            exp = o["source"]
            note = ""
        else:
            inst, obs, band, mag = "MegaPrime", "CFHT (T14)", "r-equivalent", o.get("mag_ab_r_equiv", "")
            status = "2004-2023 alternative fit only" + ("; 2004 disputed" if o["utc"].startswith("2004") else "")
            exp = o["source"]
            note = ""
        assert in_main == (site != "cfht")
        rows.append(dict(utc=o["utc"], observatory=obs, instrument=inst, ra_deg=float(o["ra_deg"]),
                         dec_deg=float(o["dec_deg"]), sigma_arcsec=round(float(o["sigma_arcsec"]), 4),
                         mag=round(float(mag), 2) if mag != "" else "", band=band, snr="", exposure_id=exp,
                         status=status, note=note,
                         source=rel(FILES["joint"] if in_main else FILES["alt"])))
    itf = load("itf")
    trk = next(t for t in itf["tracklets_in_ellipse"] if t["key"] == "H200024")
    for o in trk["obs"]:
        rows.append(dict(utc=Time(o["mjd"], format="mjd", scale="utc").isot, observatory="Subaru (T09)",
                         instrument="reported to MPC by another observer", ra_deg=o["ra"], dec_deg=o["dec"],
                         sigma_arcsec="", mag=o["line"][65:70].strip(), band=o["line"][70].strip(), snr="",
                         exposure_id="MPC ITF tracklet H200024", status="not used in any fit (post hoc comparison)",
                         note="MPC 80-column line in itf_H200024.txt", source=rel(FILES["itf"])))
    rows.sort(key=lambda r: r["utc"])
    return rows


def orbits():
    js, alt = load("joint_state"), load("alt")
    joint = load("joint")
    fo, fd, linked = load("frozen_oct14"), load("frozen_des"), load("linked")
    frame = ("Cartesian state, barycentric, ICRF equatorial axes; position in au, velocity in au/day; "
             "epoch t0 in TDB (JD). Propagated with DOP853 under the Sun and four giant planets (DE440s), "
             "light time included.")
    elem = ("Heliocentric osculating elements at t0, ecliptic J2000 (obliquity 23.439291111 deg); "
            "'linear sigma' are formal 1-sigma from the fit covariance.")
    linked_same = np.allclose(linked["state"], fo["state"], atol=1e-9, rtol=0)
    return {
        "frame": frame, "elements_convention": elem,
        "fit_parameters_note": ("fit_parameters/fit_covariance are in the internal parametrisation of the archived "
                                "code (archive/euclid-ees/subaru/code/orbit.py and link.py): tangent-plane offsets, "
                                "rates, distance and scaled radial velocity at t0. Use 'state' for propagation."),
        "solutions": [
            dict(name="2016-2023 (quoted in the brief)",
                 data="Euclid 2023 (11 VIS exposures), DECam 2023 (1), Subaru 2020-10-14..17 (4), DES 2016-09-10 (2), "
                      "2016-11-18 (1), 2018-10-18 (1)",
                 t0_tdb=js["t0_tdb"], state=js["state"], chi2=joint["chi2"], dof=joint["dof"],
                 elements=joint["elements"], element_linear_sigma=joint["element_linear_sigma"],
                 fit_parameters=joint["fit_parameters"], fit_covariance=joint["fit_covariance"],
                 source=[rel(FILES["joint"]), rel(FILES["joint_state"])]),
            dict(name="2004-2023 (alternative, not relied on)",
                 data="as above plus CFHT 2004-09-12 (2), 2004-09-14 (1), 2017-09-22 (1), 2017-11-22 (1)",
                 t0_tdb=js["t0_tdb"], t0_note="t0 not stored in this file; same t0 as the 2016-2023 solution",
                 state=alt["state"], chi2=alt["chi2"], dof=alt["dof"], elements=alt["elements"],
                 element_linear_sigma=alt["element_linear_sigma"], fit_parameters=alt["fit_parameters"],
                 fit_covariance=alt["fit_covariance"], source=[rel(FILES["alt"])]),
            dict(name="frozen before the Subaru 2020-10-14 hold-out",
                 data="Euclid 2023 (11), DECam 2023 (1), Subaru 2020-10-15..17 (3)",
                 t0_tdb=fo["t0_tdb"], state=fo["state"], source_commit=fo["source_commit"],
                 chi2=linked["chi2"] if linked_same else None, dof=linked["dof"] if linked_same else None,
                 elements=linked["elements"] if linked_same else None,
                 elements_note=("elements, chi2 from results/linked_orbit.json (same state)" if linked_same
                                else "elements not stored for this state"),
                 source=[rel(FILES["frozen_oct14"])] + ([rel(FILES["linked"])] if linked_same else [])),
            dict(name="frozen 2020-2023, before DES pixels were read",
                 data="Euclid 2023 (11), DECam 2023 (1), Subaru 2020-10-14..17 (4)",
                 t0_tdb=fd["t0_tdb"], state=fd["state"], freeze_origin_commit=fd.get("freeze_origin_commit"),
                 elements=None, elements_note="elements not stored with this snapshot",
                 source=[rel(FILES["frozen_des"])]),
        ],
    }


def subaru_predictions(kernel):
    js = load("joint_state")
    snap = dict(t0_tdb=js["t0_tdb"], symmetric_states=[js["state"]] * 13, alternatives={})
    # check: reproduce archived calculated-minus-measured for the four Subaru nights
    sub = [o for o in load("joint")["observations"] if o["site"] == "subaru"]
    t = Time([o["utc"] for o in sub], scale="utc")
    pos, _, _ = frozen.project(snap, kernel, t, "subaru", alternatives=False)
    check = []
    for o, p in zip(sub, pos):
        cm = -offset_en(float(o["ra_deg"]), float(o["dec_deg"]), *p)
        check.append(float(np.hypot(*(cm - np.array(o["refit_calculated_minus_measured_en_arcsec"])))))
    assert max(check) < 0.005, check
    visits = {}
    for r in csv.DictReader(FILES["visits"].open()):
        visits.setdefault(r["visit"], r)
    vs = sorted(visits.values(), key=lambda r: r["utc"])
    mid = Time([r["utc"] for r in vs], scale="utc") + np.array([float(r["exposure_s"]) for r in vs]) / 2 * u.s
    pos, _, _ = frozen.project(snap, kernel, mid, "subaru", alternatives=False)
    out = []
    for r, m, p in zip(vs, mid, pos):
        out.append(dict(visit=r["visit"], utc_start=r["utc"], utc_mid=m.isot, filter=r["filter"],
                        exposure_s=r["exposure_s"], seeing_fwhm_arcsec=(round(float(r["seeing_fwhm_arcsec"]), 2)
                                                                       if r["seeing_fwhm_arcsec"] else ""),
                        pred_ra_deg=round(float(p[0]), 7), pred_dec_deg=round(float(p[1]), 7)))
    return out, max(check)


def observation_index(astro, visits):
    rows = []
    eu = load("euclid_stacks")
    for e in eu["epochs"]:
        rows.append(dict(epoch=Time(e["jd"], format="jd", scale="utc").isot[:19], facility="Euclid VIS",
                         identifier=f"observation {e['obs']} (VIS stack)", archive="ESA/IRSA Euclid DR1",
                         role=f"detection, VIS {e['mag']}, S/N {e['snr']}", note=""))
    rows.append(dict(epoch="2023-12-31T01:20/01:46", facility="DECam",
                     identifier="r 4x120s + i 4x120s, proposal 2022B-926258", archive="NOIRLab Astro Data Archive",
                     role="exploratory peak used in fits", note="exposure IDs: see archive/euclid-ees/pipeline/25_decam_pilot.py"))
    hdr = load("headers")
    folder = {h["DATE-OBS"]: path.split("/")[1] for h, path in zip(hdr["headers"], hdr["paths"])}
    for v in visits:
        d = v["utc_start"][:10]
        rows.append(dict(epoch=v["utc_start"][:19], facility="Subaru HSC", identifier=f"visit {v['visit']}",
                         archive=f"HSCLA la2020/{folder.get(d, '?')}/HSC-R2; PROP-ID o20121",
                         role="hold-out night" if d == "2020-10-14" else "search night", note=""))
    for r in astro:
        if r["instrument"].startswith(("DECam (DES)", "MegaPrime")):
            rows.append(dict(epoch=r["utc"][:19], facility=r["instrument"], identifier=r["exposure_id"],
                             archive=("NOIRLab Astro Data Archive, DES 2012B-0001" if "DES" in r["instrument"]
                                      else "CADC"), role=r["status"], note=""))
    rows.append(dict(epoch="2019-11-01", facility="Subaru (T09)", identifier="MPC ITF tracklet H200024",
                     archive="MPC Isolated Tracklet File", role="post hoc comparison only",
                     note="pixels not examined; submitter unknown"))
    return rows


def write_csv(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel", type=Path, required=True)
    a = p.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    astro = astrometry()
    write_csv(OUT / "astrometry.csv", astro)
    (OUT / "orbits.json").write_text(json.dumps(orbits(), indent=1) + "\n")
    visits, check = subaru_predictions(a.kernel)
    write_csv(OUT / "subaru2020_visit_predictions.csv", visits)
    write_csv(OUT / "observation_index.csv", observation_index(astro, visits))
    trk = next(t for t in load("itf")["tracklets_in_ellipse"] if t["key"] == "H200024")
    (OUT / "itf_H200024.txt").write_text("".join(o["line"] + "\n" for o in sorted(trk["obs"], key=lambda o: o["mjd"])))
    shutil.copyfile(FILES["headers"], OUT / "subaru2020_headers.json")
    manifest = dict(generated_by="brief/code/make_supplement.py",
                    kernel_sha256=hashlib.sha256(a.kernel.read_bytes()).hexdigest(),
                    subaru_residual_reproduction_max_arcsec=check,
                    inputs={rel(f): sha(f) for f in FILES.values()},
                    outputs={f.name: sha(f) for f in sorted(OUT.iterdir())
                             if f.is_file() and f.name not in ("MANIFEST.json", "README.md", "MISSING.md")})
    (OUT / "MANIFEST.json").write_text(json.dumps(manifest, indent=1) + "\n")
    print("astrometry rows", len(astro), "visits", len(visits), "residual check", round(check, 5))


if __name__ == "__main__":
    main()
