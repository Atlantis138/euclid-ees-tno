from orbit import *
import orbit, csv

V = Path("../2026-12-12-p1583-vis/results")
R = [
    r
    for r in csv.DictReader(open(V / "vis.csv"))
    if float(r["margin"]) > 25
    and r["bad"] == r["flag"] == "0"
    and float(r["forced"]) >= 5
]
cov = json.load(open(V / "coverage.json"))
solar_system_ephemeris.set("/tmp/de440s.bsp")


def inputs(target, use, date):
    t = Time([cov[r["ID"]]["jd"] for r in R], format="jd")
    return (
        t,
        Time(2460309.564210046, format="jd"),
        np.r_[[float(r["ra"]) for r in R], 12.832268965274631],
        np.r_[[float(r["dec"]) for r in R], 5.751503548539299],
        np.array([np.hypot(0.187 / float(r["snr"]), 0.008) for r in R]),
        np.array([r["ID"][:5] for r in R]),
        dict(pos_err_arcsec=0.103, delta=34.433),
    )


orbit.inputs = inputs
if __name__ == "__main__":
    for sig in [0.15, 0.45, 1e5]:
        a, state, m = model(
            "583",
            False,
            None,
            Path("results"),
            decam_floor=np.sqrt(sig**2 - 0.103**2),
            rv_grid=np.arange(-11, 11.01, 0.2) / 1731.457,
        )
        print(sig, len(a), flush=True)
        if not a:
            continue
        b = min(a, key=lambda r: abs(r[0]))
        print(
            m,
            b[1],
            np.sqrt(b[2].diagonal()),
            b[4],
            b[5],
            b[6][-1],
            a[0][0] * 1731,
            a[-1][0] * 1731,
            flush=True,
        )
        np.savez(
            "results/grid" + str(sig),
            s=[r[3] for r in a],
            rv=[r[0] for r in a],
            p=[r[1] for r in a],
            cov=[r[2] for r in a],
            t=m["t0_tdb"],
        )
