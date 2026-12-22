"""Propagate all six fitted parameters including correlations to a new date."""

from fit import *
from hs import anchors


def linear(z, fn, position=True):
    p = np.array(z["p"])
    D = np.linalg.cholesky(z["cov"]).T
    J = []
    for d in D:
        a, b = fn(p + d * 0.01), fn(p - d * 0.01)
        J.append((residual(a, b) if position else a - b) / 0.02)
    return np.moveaxis(J, 0, -1)


def ellipse(z, fn):
    J = linear(z, fn)
    cov = J @ np.swapaxes(J, -1, -2)
    return fn(z["p"]), cov


if __name__ == "__main__":
    z = load(O / "fit_train.json")
    vs = anchors(True, 14)
    ts = Time([v["mjd"] + 75 / 86400 for v in vs], format="mjd")
    center = ts.mean()
    dates = Time([center.mjd, *ts.mjd], format="mjd")
    fn = track(dates)
    coords, S = ellipse(z, fn)
    velocity = np.polyfit(
        (ts.mjd - center.mjd) * 24,
        residual(coords[1:], np.broadcast_to(coords[0], coords[1:].shape)),
        1,
    )[0]
    print(coords[0], velocity, S[0])
    dump(
        O / "prediction.json",
        dict(
            source="fit_train.json",
            utc=dates.isot,
            mjd=dates.mjd,
            visits=["reference"] + [v["visit"] for v in vs],
            sky=coords,
            rate=velocity,
            covariance_en=S,
            semiaxes=3.44 * np.sqrt(np.linalg.eigvalsh(S[0]) + 0.25**2),
            integrator_check=residual(predict([z["p"]], dates)[0], coords),
        ),
    )
