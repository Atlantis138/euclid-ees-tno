from archives import *
from fit import *
from scipy.interpolate import CubicSpline

if __name__ == "__main__":
    fit = load(O / ("fit_" + cmd[0] + ".json"))
    p = fit["p"]
    ps = [p] + [
        np.array(p) + sign * d
        for d in np.linalg.cholesky(fit["cov"]).T
        for sign in [1, -1]
    ]
    T = path(ps)
    tag = "window_" + cmd[0]
    lookup(T, tag)
    rows = load(O / (tag + ".json"))["rows"]
    for r in rows:
        q = T(r["mjd"])
        co = np.array([3600 * np.cos(np.radians(q[0, 1])), 3600])
        J = (q[1::2] - q[2::2]) * co / 2
        r.update(sky=q[0], sigma=np.sqrt(np.linalg.eigvalsh(J.T @ J)))
    dump(O / (tag + ".json"), dict(rows=rows))
    print(
        Counter(
            (r.get("proposal"), r.get("caldat", "")[:4])
            for r in rows
            if r["nom"] < 1.08
        )
    )
    for r in rows:
        if (
            r["nom"] < 1.08
            and r.get("exposure", 0) >= 85
            and r.get("OBJECT") != "P5_color"
        ):
            print(
                r["caldat"],
                r["ifilter"][0],
                r["exposure"],
                r["seeing"],
                r["nom"],
                r["sigma"],
                r["sky"],
            )
