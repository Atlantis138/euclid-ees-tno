"""Nonlinear distance profile through the two October blocks, no P5."""

from associate import *
from archives import path


def constrained(f, step, fn, pos):
    p0 = np.array(f["p"])
    cov6 = np.array(f["cov"])
    sd = cov6[4, 4] ** 0.5
    start = p0 + cov6[4] / sd * step
    mask = np.arange(6) != 4

    def obj(x):
        p = start.copy()
        p[mask] = x
        return np.r_[short(p), (residual(fn(p), pos) / 0.08).ravel()]

    fit = least_squares(obj, start[mask], jac="3-point", x_scale="jac", method="trf")
    p = start.copy()
    p[mask] = fit.x
    return dict(
        s=step,
        p=p,
        chi2=2 * fit.cost,
        el=elements(physical(p), t0),
        p5_res=(modern(p[:5], p[5] / K) - y)[-1],
        converged=fit.success,
    )


if __name__ == "__main__":
    r = load(O / "fitsT+0.json")[0]["noP5"]
    psf = load(O / "photT+0.json")[69]["psf"]
    _, fn, pos, _ = context("T+0", psf)
    out = [constrained(r, i / 12.5, fn, pos) for i in range(-43, 44)]
    dump(O / "profile.json", out)
    print(out[0], out[-1], flush=True)
    rows = load(O / "footprints.json")["rows"]
    T = path([out[i]["p"] for i in (43, 42, 44)])
    for z in rows:
        q = T(z["mjd"])
        sig = np.linalg.norm(residual(q[2:], q[1:2])[0]) / 0.16
        z.update(sky=q[0], sigma=[0, sig])
    dump(O / "window_train.json", dict(rows=rows))
