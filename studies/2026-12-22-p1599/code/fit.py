from family import *
import ctypes
from numpy.ctypeslib import ndpointer

lib = W / "fast.so"
if not lib.exists():
    subprocess.run(
        ["g++", "-shared", "-O3", "-fPIC", str(root / "code/fast.cpp"), "-o", str(lib)],
        check=True,
    )
step = ctypes.CDLL(str(lib)).steps
step.argtypes = [ndpointer(dtype="d", flags="C_CONTIGUOUS")] * 3 + [
    ctypes.c_double,
    ctypes.c_int,
]
step.restype = None
from functools import lru_cache


@lru_cache(None)
def system():
    jd = np.arange(-11000.0, 1400.0, 3.0)
    t = Time(t0 + jd, format="jd", scale="tdb")
    return CubicSpline(
        jd,
        np.stack(
            [get_body_barycentric(name, t).xyz.to_value(u.au).T for name in MASSES],
            axis=1,
        ),
    ), GM * np.array(list(MASSES.values()))


def track(t, site=SUBARU, ob=None):
    spl, m = system()
    if ob is None:
        ob = topocenter(t, site)
    dt = t.tdb.jd - t0
    T = dt.mean()
    assert np.ptp(dt) < 2
    n = int(abs(T) / 15) + 1
    eph = np.ascontiguousarray(spl(np.linspace(0, T, n * 2 + 1)))

    def position(p):
        s = physical(p)
        step(s, eph, m, T / n, n)
        diff = eph[-1] - s[:3]
        a = diff.T @ (m / np.linalg.norm(diff, axis=1) ** 3)
        u = dt - T
        for _ in range(4):
            x = s[:3] + s[3:] * u[:, None] + a * (0.5 * u**2)[:, None] - ob
            u = dt - T - np.linalg.norm(x, axis=1) / C
        return sky(x)

    return position


def residual(pred, obs):
    diff = pred - obs
    diff[:, 0] = (diff[:, 0] + 180) % 360 - 180
    diff[:, 0] *= np.cos(np.radians(obs[:, 1]))
    return diff * 3600


def solve(initial, groups, sd=None, S=cov, fast=False):
    def f(p):
        return np.concatenate(
            [short(p, sd, S)]
            + [(residual(fn(p), obs) / sig).ravel() for fn, obs, sig in groups]
        )

    def jac(p):
        dp = np.diag([2e-5, 2e-5, 2e-6, 2e-6, 1e-5, 1e-5])
        return np.column_stack([(f(p + d) - f(p - d)) / (2 * d.max()) for d in dp])

    fit = least_squares(
        f,
        initial,
        x_scale="jac",
        jac="2-point" if fast else jac,
        method="lm",
        max_nfev=45 if fast else 150,
        ftol=1e-8,
    )
    p = fit.x
    return dict(
        p=p,
        el=elements(physical(p), t0),
        chi2=fit.fun @ fit.fun,
        dof=len(fit.fun) - 6,
        maxz=max(abs(fit.fun)),
        vis_chi=short(p) @ short(p),
        p5_res=(modern(p[:5], p[-1] / K) - y)[-1],
        converged=bool(fit.success),
        z=fit.fun,
        cov=np.linalg.inv(fit.jac.T @ fit.jac),
        state=physical(p),
    )


def site(code):
    if code == "T09":
        return SUBARU
    if code == "W84":
        return W84
    row = next(
        l for l in (W / "ObsCodes.html").read_text().splitlines() if l[:3] == code
    )
    ang = np.radians(float(row[4:13]))
    c = float(row[13:21])
    return EarthLocation.from_geocentric(
        *(6378137 * np.array([c * np.cos(ang), c * np.sin(ang), float(row[21:30])])),
        unit="m"
    )


if __name__ == "__main__":
    import warnings

    warnings.filterwarnings("ignore")
    leads = load(O / "itf.json")["leads"]
    out = []
    check = []
    for i, r in enumerate(leads):
        key = r["key"]
        if key.endswith("273"):
            continue
        try:
            a = np.array(r["obs"])
            t = Time(a[:, 0], format="mjd")
            sta = site(key[-3:])
            fn = track(t, sta)
            if len(check) < 4:
                check.append(
                    np.max(
                        np.abs(
                            residual(
                                fn(r["initial"]), predict([r["initial"]], t, sta)[0]
                            )
                        )
                    )
                )
            fit = solve(r["initial"], [(fn, a[:, 1:], 0.30)], fast=True)
            z = {
                k: fit[k]
                for k in [
                    "p",
                    "el",
                    "chi2",
                    "dof",
                    "maxz",
                    "vis_chi",
                    "p5_res",
                    "converged",
                ]
            }
            if z["chi2"] < 100:
                print(key, z, flush=True)
            out.append(dict(index=i, key=key, **z))
        except Exception as e:
            out.append(dict(index=i, key=key, error=str(e)))
        if i % 100 == 0:
            print(i, flush=True)
    dump(O / "link_itf.json", dict(check=check, tests=out))
