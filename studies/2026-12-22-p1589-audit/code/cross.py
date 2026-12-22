"""Delete all nonconstant modes of one arc. Predict them with full covariance."""

from common import *
from fit import *
from scipy.stats import chi2
from scipy.linalg import block_diag
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
from astropy.coordinates import get_sun


def basis(times, S):
    t = (times - times.mean()) * 24.0
    X = np.vander(t, N=3, increasing=True)
    L = np.linalg.cholesky(S)
    B = np.linalg.solve(L, X)
    Q, U = np.linalg.qr(B, mode="complete")
    Q[:, :3] *= np.sign(np.diag(U[:3]))
    M = Q.T @ np.linalg.inv(L)
    assert np.max(abs(M @ S @ M.T - np.eye(len(t)))) < 1e-10
    assert np.max(abs((M @ X)[2:, :2])) < 1e-8
    return M, np.diag(M @ X)


def controls():
    ctrl = read("control_vet")
    k = read("308933")
    t = np.array([r["mjd"] for r in ctrl])
    obs = np.array([r["psf"]["radec"] for r in ctrl])
    ep = CubicSpline(k["mjd"], k["sky"])(t)
    m, d = basis(t, np.eye(3) * 0.08**2)
    z = m @ residual(obs, ep)
    assert np.max(abs(z)) < 1.5
    rng = np.random.default_rng(par["seed"])
    a = rng.normal(size=(50000, 3)) * 0.08 @ m.T
    return dict(
        known_obs_minus_horizons_modes=z,
        known_rate_difference=z[1] / d[1],
        gaussian_cov=np.cov(a.T),
    )


def geometry(sigma=0.08, floor=0.01, gaia=False):
    rows = read("hold") + read("training")
    tm = np.array([r["mjd"] for r in rows])
    h = (
        np.array([r["psf"]["radec"] for r in rows])
        if not gaia
        else np.array([r["corrected"] for r in load(R / "gaia.json")["target"]])
    )
    te, _, _, _, sig, group, _ = inputs()
    S = np.diag(sig**2) + floor**2 * (group[None] == group[:, None])
    M, d = basis(te.mjd, S)
    H, b = basis(tm, np.eye(4) * sigma**2)
    f = [track(Time([t], format="mjd")) for t in tm]

    def skyh(p):
        return np.array([fn(p)[0] for fn in f])

    def skyv(p):
        return modern(p[:5], p[5] / K)[:-1]

    def modes(p):
        return np.vstack([M @ (skyv(p) - y[:-1]), H @ residual(skyh(p), h)])

    return modes, H, M, d, b, h, tm, skyh, skyv


def derivative(fn, p):
    dx = np.diag([0.0001, 0.0001, 0.00001, 0.00001, 0.00003, 0.00003])
    return np.column_stack(
        [(fn(p + q).ravel() - fn(p - q).ravel()) / (2 * max(q)) for q in dx]
    )


def optimize(fn, p):
    fit = least_squares(
        lambda x: fn(x).ravel(),
        p,
        jac=lambda p: derivative(fn, p),
        x_scale="jac",
        method="lm",
        max_nfev=120,
    )
    covar = np.linalg.inv(fit.jac.T @ fit.jac)
    return fit.x, covar, fit.fun @ fit.fun, fit.success


def statistic(r, V):
    t = r @ np.linalg.solve(V, r)
    return dict(chi=t, df=len(r), tail=chi2.sf(t, len(r)))


def test(sigma=0.08, floor=0.01, gaia=False):
    model, H, M, d, b, h, tm, skyh, skyv = geometry(sigma, floor, gaia)
    p0 = read("fit_link")["p"]
    full, C, chi, ok = optimize(model, p0)
    result = dict(
        chi2=chi,
        p=full,
        converged=ok,
        full_rates_hsc=(H @ skyh(full))[1]
        * [3600 * np.cos(np.radians(h[:, 1].mean())), 3600]
        / b[1],
    )
    for label, omit, meas, fun, Q, scale0 in [
        ("HSC", np.arange(11, 14), h, skyh, H, b),
        ("VIS", np.arange(1, 10), y[:-1], skyv, M, d),
    ]:
        keep = np.setdiff1d(np.arange(14), omit)
        train = lambda p: model(p)[keep]
        withheld = lambda p: model(p)[omit]
        x, C, tr, ok = optimize(train, full)
        r = withheld(x).ravel()
        J = derivative(withheld, x)
        V = np.eye(len(r)) + J @ C @ J.T
        rate_cov = V[:2, :2] / scale0[1] ** 2
        accel_cov = 4 * V[2:4, 2:4] / scale0[2] ** 2
        coord_scale = (
            [3600 * np.cos(np.radians(h[:, 1].mean())), 3600]
            if label == "HSC"
            else [1.0, 1.0]
        )
        rates = [(Q @ v)[1] * coord_scale / scale0[1] for v in [meas, fun(x)]]
        acc = [2 * (Q @ v)[2] * coord_scale / scale0[2] for v in [meas, fun(x)]]
        el = elements(physical(x), t0)
        info = dict(
            p=x,
            sd=np.sqrt(np.diag(C)),
            el=el,
            converged=ok,
            training_chi=tr,
            delta_chi=chi - tr,
            withheld=statistic(r, V),
            rate_test=statistic(r[:2], V[:2, :2]),
            accel_test=statistic(r[2:4], V[2:4, 2:4]),
            observed_rate=rates[0],
            predicted_rate=rates[1],
            rate_sigma=np.sqrt(np.diag(rate_cov)),
            rate_cov=rate_cov,
            acc_obs=acc[0],
            acc_pred=acc[1],
            acc_sigma=np.sqrt(np.diag(accel_cov)),
            measurement_rate_sd=1 / abs(scale0[1]),
            residual_modes=r,
            predictive_cov=V,
        )
        if label == "VIS":
            sun = get_sun(inputs()[0].mean()).cartesian.xyz.value
            anti = -sun @ tan / np.linalg.norm(sun @ tan)
            info["k"] = [v @ anti for v in acc] + [np.sqrt(anti @ accel_cov @ anti)]
        result[label] = info
    # HSC only ordinary linear extrapolation including propagating .08 per coordinate.
    co = np.array([3600 * np.cos(np.radians(h[:, 1].mean())), 3600])
    B = np.c_[np.ones(4), 24 * (tm - tm.mean())]
    weights = B[0] @ np.linalg.pinv(B[1:])
    off = (weights @ (h[1:] - h[0])) * co
    result["hsc_only"] = dict(
        weights=weights,
        offset=off,
        norm=np.linalg.norm(off),
        combined_sd=sigma * np.sqrt(1 + weights @ weights),
    )
    rows = read("hold") + read("training")
    result["free_rates"] = []
    for r in rows:
        epochs = np.array(r["epochs"])
        coords = track(Time(epochs, format="mjd"))(full)
        v = np.polyfit((epochs - epochs.mean()) * 24, coords * co, 1)[0]
        result["free_rates"].append(
            dict(
                predicted=v,
                observed=r["measured_rate"],
                formal=r["motion"]["formal"][4:6],
            )
        )
    return result


if __name__ == "__main__":
    out = {"control": controls()}
    for tag, kw in [
        ("reference", {}),
        ("tight", dict(sigma=0.04)),
        ("loose", dict(sigma=0.16, floor=0.025)),
        ("gaia", dict(gaia=True)),
    ]:
        if tag == "gaia" and "fits" not in load(R / "gaia.json"):
            continue
        q = test(**kw)
        print(tag, q["chi2"], q["hsc_only"]["norm"], flush=True)
        for arc in ["VIS", "HSC"]:
            v = q[arc]
            print(
                arc,
                v["p"][4:],
                v["el"][0],
                v["delta_chi"],
                v["observed_rate"],
                v["predicted_rate"],
                v["rate_sigma"],
                v["rate_test"],
                v.get("k"),
                flush=True,
            )
        out[tag] = q
        save("cross", out)
