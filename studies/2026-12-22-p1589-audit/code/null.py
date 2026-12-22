"""Conditional unrelated-object rate trials with a relocated MPC Distant population."""

from cross import *
from distant import helio, el, names
from scipy.stats import qmc
from scipy.spatial import cKDTree
from numpy.linalg import norm
from time import monotonic

rng = np.random.default_rng(par["seed"])
model, H, M, ds, b, h, tm, ph, pv = geometry()
central = h.mean(0)
coords = np.array([3600 * np.cos(np.deg2rad(central[1])), 3600])
dt = (tm - tm.mean()) * 24
eps = np.deg2rad(23.4392911)
rot = np.array(
    [[1.0, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
)


def basis3(v):
    v = v / norm(v, axis=-1, keepdims=True)
    east = np.cross([0, 0, 1], v)
    east /= norm(east, axis=1, keepdims=True)
    return np.stack([v, east, np.cross(v, east)], axis=2)


def population():
    t = Time(tm, format="mjd")
    obs = (
        topocenter(t, SUBARU) - get_body_barycentric("sun", t).xyz.to_value(u.au).T
    ) @ rot.T
    tcen = Time(tm.mean(), format="mjd")
    E = (
        topocenter(tcen, SUBARU) - get_body_barycentric("sun", tcen).xyz.to_value(u.au)
    ) @ rot.T
    # Preserve each object's heliocentric radial, longitudinal and latitudinal velocities.
    legit = (el[:, 0] > 0) & (el[:, 1] >= 0) & (el[:, 1] < 1)
    sample = el[legit]
    epoch = tcen.tdb.jd
    pos = helio(sample, epoch)
    v = (helio(sample, epoch + 0.01) - helio(sample, epoch - 0.01)) / 0.02
    radius = norm(pos, axis=1)
    take = (radius >= 20) & (radius <= 100)
    radius = radius[take]
    pos = pos[take]
    v = v[take]
    los = vector(*central) @ rot.T
    d = -los @ E + np.sqrt((los @ E) ** 2 + radius**2 - E @ E)
    x = E + d[:, None] * los
    beta = np.degrees(np.arcsin(pos[:, 2] / radius))
    newbeta = np.degrees(np.arcsin(x[:, 2] / radius))
    delta = abs(beta - newbeta)
    old = basis3(pos)
    new = basis3(x)
    vel = np.einsum("ijk,ilk,il->ij", new, old, v)
    assert np.max(abs(norm(v, axis=1) - norm(vel, axis=1))) < 1.0e-10
    acc = -GM * x / radius[:, None] ** 3
    times = t.tdb.jd - epoch
    delay = times[None, :, None]
    for _ in range(3):
        diff = (
            x[:, None, :]
            + vel[:, None, :] * delay
            + 0.5 * acc[:, None, :] * delay**2
            - obs
        )
        delay = times[None, :, None] - (norm(diff, axis=2) - d[:, None])[:, :, None] / C
    angles = sky(diff @ rot)
    offsets = (angles - angles.mean(1, keepdims=True)) * coords
    rates = np.einsum("nki,k->ni", offsets, H[1] / b[1])
    rem = offsets - rates[:, None] * dt[None, :, None]
    return delta, rates, rem, radius


def ratefield(q):
    scale = [3600 * np.cos(np.radians(q[1])), 3600]

    def data(p):
        return np.vstack([M @ (pv(p) - y[:-1]), H @ ((ph(p) - q) * scale)])

    x, c, chi, ok = optimize(lambda p: data(p)[:11], read("fit_link")["p"])
    J = derivative(data, x)[22:]
    V = np.eye(6) + J @ c @ J.T
    rate = data(x)[11] / b[1]
    e = elements(physical(x), t0)
    return dict(
        q=q,
        p=x,
        chi=chi,
        el=e,
        rate=rate,
        V=V,
        converged=ok,
        forecast=(ph(x) - ph(x).mean(0)) * scale,
    )


def meshes():
    out = []
    for k in ["central", "east", "west", "south"]:
        q = read(k + "15")
        gs, ts, arr = None, None, None
        c = q["centroid"]
        for a in np.arange(-330, 360, 60):
            for d in np.arange(-150, 180, 60):
                # Translate a 15 October sky coordinate to the four-night mean.
                z = c + np.array([a, d]) / coords + (central - h[1])
                r = ratefield(z)
                r.update(tile=k, offset=np.array([a, d]))
                out.append(r)
        print(k, len(out), sum(x["converged"] for x in out), flush=True)
    save("field", out)
    return out


def controls():
    test = ratefield(central)
    np.testing.assert_allclose(
        test["rate"],
        load(R / "cross.json")["reference"]["HSC"]["predicted_rate"],
        atol=1e-6,
    )
    np.testing.assert_allclose(
        np.array(test["V"])[:2, :2] / b[1] ** 2,
        load(R / "cross.json")["reference"]["HSC"]["rate_cov"],
        rtol=0.001,
    )
    print("center", test["rate"], test["chi"], flush=True)
    return test


def integrate(fields, rates, band, limits):
    # Uniform quadrature over each whitened velocity ellipse, averaging exact Gaussian kernels.
    draws = qmc.Sobol(d=2, scramble=True, seed=5891222).random_base2(7)
    uv = (
        np.sqrt(draws[:, :1])
        * np.c_[np.cos(2 * np.pi * draws[:, 1]), np.sin(2 * np.pi * draws[:, 1])]
    )
    centers = np.array([r["rate"] for r in fields])
    S = np.array([r["V"] for r in fields])[:, :2, :2] / b[1] ** 2
    A = np.pi * np.sqrt(np.linalg.det(S))
    B = np.linalg.cholesky(S)
    shape = uv @ B.transpose(0, 2, 1)
    vals = []
    # Gaussian density on fine grid near the admissible region.
    from scipy.interpolate import RectBivariateSpline

    lo, hi = centers.min(0) - 0.65, centers.max(0) + 0.65
    gx, gy = [np.linspace(a, c, 321) for a, c in zip(lo, hi)]
    kx = np.exp(-0.5 * ((gx[:, None] - rates[:, 0]) / band) ** 2)
    ky = np.exp(-0.5 * ((gy[:, None] - rates[:, 1]) / band) ** 2)
    F = RectBivariateSpline(gx, gy, kx @ ky.T / (len(rates) * 2 * np.pi * band**2))
    bounded = np.array([r["el"][0] > 0 for r in fields])
    for u in limits:
        xy = centers[:, None] + shape * np.sqrt(u)
        assert np.all(xy >= lo) and np.all(xy <= hi)
        dens = F.ev(*xy.transpose(2, 0, 1)).mean(1)
        v = A * u * dens
        vals.append(
            dict(
                level=u,
                probability=v.mean(),
                bound_center=(v * bounded).mean(),
                by_tile=v.reshape(4, -1).mean(1),
                kernel_upper=(A * u).mean() / (2 * np.pi * band**2),
            )
        )
    return vals


def generate(fields, rates, rem, band, limits, n):
    centers = np.array([r["rate"] for r in fields])
    S = np.array([r["V"] for r in fields])[:, :2, :2] / b[1] ** 2
    inv = np.linalg.inv(S)
    ids = rng.integers(len(fields), size=n)
    select = rng.integers(len(rates), size=n)
    sample = rates[select] + rng.normal(size=(n, 2)) * band
    noise = rng.normal(size=(n, 2)) / b[1]
    dif = sample + noise - centers[ids]
    metric = np.einsum("ki,kij,kj->k", dif, inv[ids], dif)
    counts = [int(sum(metric <= x)) for x in limits]
    print("trials", n, counts, flush=True)
    return dict(N=n, counts=counts), (ids, select, sample, noise, metric)


def full_test(fields, rem, draws):
    ids, select, sample, noise, metric = draws
    audits = []
    ranges = [(0, 1), (1, 6), (6, 25), (25, 60), (60, 120), (120, np.inf)]
    for a, j in ranges:
        pool = np.flatnonzero((metric > a) & (metric <= j))
        for i in rng.choice(pool, size=min(len(pool), 36), replace=False):
            r = fields[ids[i]]
            velocity = sample[i] + noise[i]
            offset = dt[:, None] * velocity + rem[select[i]]
            # Remaining two HSC contrast modes have independent unit errors.
            offset += 0.08**2 * H[2:].T @ rng.normal(size=(2, 2))
            q = np.array(r["q"])
            scale = np.array([3600 * np.cos(np.radians(q[1])), 3600])

            def f(p):
                return np.vstack(
                    [M @ (pv(p) - y[:-1]), H @ ((ph(p) - q) * scale - offset)]
                )

            x, _, cf, ok = optimize(f, r["p"])

            def fr(p):
                return f(p)[:12]

            _, _, cr, okr = optimize(fr, x)
            e = elements(physical(x), t0)
            audits.append(
                dict(
                    bin=a,
                    stat=metric[i],
                    rate_nonlinear=cr - r["chi"],
                    full_nonlinear=cf - r["chi"],
                    chi=cf,
                    maxz=max(abs(f(x).ravel())),
                    converged=bool(ok and okr),
                    bound=e[0] > 0,
                    field=int(ids[i]),
                    velocity=velocity,
                )
            )
        print("checked", a, len(audits), flush=True)
    save("null_refit", audits)


if __name__ == "__main__":
    test = controls()
    delta, rates, rem, radii = population()
    fields = meshes() if "reuse" not in cmd else load(R / "field.json")
    ref = load(R / "cross.json")["reference"]["HSC"]
    limits = [ref["rate_test"]["chi"], *par["association_chi"]]
    results = dict(center=test, limits=limits, tile_area=0.08, tests=[])
    for lim in [2.0, 1.0, 4.0]:
        idx = delta <= lim
        for bw in par["rate_bandwidth"]:
            values = integrate(fields, rates[idx], bw, limits)
            results["tests"].append(
                dict(
                    latitude=lim,
                    n=int(idx.sum()),
                    rate_quantiles=np.percentile(rates[idx], [5, 50, 95], axis=0),
                    bandwidth=bw,
                    rates=values,
                )
            )
            print(
                lim,
                idx.sum(),
                bw,
                [round(v["probability"], 6) for v in values],
                flush=True,
            )
            if lim == 2 and bw == 0.05:
                results["direct"], draws = generate(
                    fields, rates[idx], rem[idx], bw, limits, par["null_draws"]
                )
                save("null", results)
                full_test(fields, rem[idx], draws)
            save("null", results)
