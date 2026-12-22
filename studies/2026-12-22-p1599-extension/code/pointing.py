"""Comparison ephemerides. No inferred confidence envelope or observability guarantee."""

from shared import *
from astropy.coordinates import SkyCoord, AltAz, get_body


def main():
    names = ["retained", "plane_no17", "recent_only", "local", "rival972", "rival973"]
    s = [
        p0,
        load(R / "joint.json")["joint"]["p"],
        load(R / "plane_result.json")["peaks"][0]["p"],
        load(R / "local_smooth.json")["cases"]["all"]["p"],
        *rivals,
    ]
    dates = [
        "2026-12-25T05:30",
        "2027-01-04T05:00",
        "2027-06-30T14:00",
        "2027-07-30T13:00",
        "2027-08-31T12:00",
        "2027-09-28T10:00",
        "2027-10-01T10:00",
        "2027-10-28T08:00",
    ]
    out = []
    tcheck = Time(["2023-12-30T23:00"] + dates)
    checks = predict(s, tcheck)
    for i, utc in enumerate(dates):
        ts = Time(utc) + [-0.5, 0, 0.5] * u.hour
        assert ts[-1].tdb.jd - t0 < 1398
        xyz = coords(ts.utc.mjd, ps=s)
        center = xyz[:, 1]
        v = residual(xyz[:, 2], xyz[:, 0])
        ref = SkyCoord(*center[0], unit=u.deg)
        ti = ts[1]
        moon = get_body("moon", ti, SUBARU)
        sun = get_body("sun", ti, SUBARU)
        frame = AltAz(obstime=ti, location=SUBARU)
        alt = ref.transform_to(frame)
        dif = residual(center, center[[0]])
        sep = alt.separation(moon.transform_to(frame)).deg
        error = np.max(np.abs(residual(checks[:, i + 1], center)))
        out.append(
            dict(
                utc=utc,
                sky=center,
                arcsec_hr=v,
                en_arcsec=dif,
                alt_deg=alt.alt.deg,
                sun_alt_deg=sun.transform_to(frame).alt.deg,
                moon_sep_deg=sep,
                max_dop853_delta_arcsec=error,
            )
        )
        print(
            utc,
            center[0],
            np.round(v[0], 3),
            np.round([alt.alt.deg, sep, error, *np.linalg.norm(dif, axis=1)], 5),
            flush=True,
        )
    save("planning", dict(names=names, rows=out))
    with (R / "pointing.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            [
                "T09_UTC",
                "track",
                "ICRF_RA_deg",
                "ICRF_Dec_deg",
                "east_arcsec_h",
                "north_arcsec_h",
                "delta_east_arcsec",
                "delta_north_arcsec",
                "retained_alt_deg",
                "sun_alt_deg",
                "moon_separation_deg",
            ]
        )
        for r in out:
            for j, name in enumerate(names):
                w.writerow(
                    [
                        r["utc"],
                        name,
                        *np.round(r["sky"][j], 8),
                        *np.round(np.r_[r["arcsec_hr"][j], r["en_arcsec"][j]], 5),
                        *np.round(
                            [r["alt_deg"], r["sun_alt_deg"], r["moon_sep_deg"]], 2
                        ),
                    ]
                )


if __name__ == "__main__":
    main()
