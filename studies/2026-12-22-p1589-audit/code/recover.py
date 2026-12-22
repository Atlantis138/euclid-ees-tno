"""Coherent DECam scans in radial velocity and the leading conditional orbit direction."""

from difference import *
from itertools import groupby


def family_grid():
    # Transport the selected unit mode in whitened data space along the nonlinear profile.
    model = geometry()[0]
    prof = read("profile")[18:69]
    ps = np.array([r["p"] for r in prof])
    s = np.array([r["s"] for r in prof])
    assert np.allclose(s, np.linspace(-2, 2, 51))
    axis0 = np.array(load(R / "width.json")["basis"])[:, 0]
    mode = derivative(model, ps[25])[:, :5] @ axis0
    rows = []
    axes = []
    for j, p in enumerate(ps):
        J = derivative(model, p)[:, :5]
        axis = np.linalg.lstsq(J, mode, rcond=None)[0]
        axis = np.r_[axis / np.linalg.norm(J @ axis), 0]
        axes.append(axis)
        penalty = [
            np.sum(model(p + v * axis) ** 2) - np.sum(model(p) ** 2)
            for v in [-2.0, -1.0, 1.0, 2.0]
        ]
        rows.append(dict(s=s[j], p=p, axis=axis, cost=penalty))
    save("transport", rows)
    return s, ps, np.array(axes)


def curve(row, job, grid, t, model, ctrl):
    w = WCS(fits.getheader(D / "requests" / row["template"])).celestial
    if ctrl:
        center = np.array(job["sky"])
        loc = center[None, None, :] + np.stack(
            np.meshgrid(grid * 2, t), axis=2
        ) / scale(center)
        normal = np.array([0.0, 1.0])
        err = 0
    else:
        fn = track(Time([row["mjd"]], format="mjd"), W84)
        s, p, d = model
        coords = np.array(
            [[fn(q + k * a)[0] for q, a in zip(p, d)] for k in [-2, 0, 2]]
        )
        center = coords[1, 25]
        co = scale(center)
        vec = (coords[1, 26] - coords[1, 24]) * co
        normal = np.array([-vec[1], vec[0]]) / np.linalg.norm(vec)
        left, c, right = CubicSpline(s, coords, axis=1)(grid)
        u = t[:, None, None] / 2
        loc = c + u * ((right - left) * 0.5 + u * ((left + right) * 0.5 - c))
        err = 0.0
        for i, j in [(3, 151), (15, 711), (14, 987)]:
            direct = fn(CubicSpline(s, p + t[i] * d)(grid[j]))[0]
            err = max(err, np.linalg.norm((direct - loc[i, j]) * co))
    xy = w.all_world2pix(loc.reshape(-1, 2), 0).reshape(loc.shape)
    # TAN is essentially affine across these offsets. Check the full WCS at grid corners.
    unit = np.diff(
        w.all_world2pix(center + np.array([0, 1])[:, None] * normal / scale(center), 0),
        axis=0,
    )[0]
    for corner in [[0, 0], [-1, -1]]:
        a, b = corner
        exact = w.all_world2pix([loc[a, b] + 55 * normal / scale(center)], 0)[0]
        err = max(err, np.linalg.norm(xy[a, b] + 55 * unit - exact) * 0.262)
    return xy.astype("f"), unit.astype("f"), err


def safe(a):
    return np.where(np.isfinite(a), a, -999)


def run(ctrl):
    tag = "control" if ctrl else "target"
    if not ctrl:
        assert load(R / "recover_control.json")["pipeline_control"]
    rows = load(R / ("maps_" + tag + ".json"))
    jobs = {r["md5sum"]: r for r in sample_rows(ctrl)}
    rng = np.random.default_rng(par["seed"])
    shifts = np.r_[0.0, rng.uniform(12, 55, 500) * rng.choice([-1.0, 1.0], 500)].astype(
        "f"
    )
    ng = 2 if ctrl else 3
    grid = np.linspace(-2, 2, 41 if ctrl else 1001)
    t = np.linspace(-2, 2, 21)
    model = None if ctrl else family_grid()
    shape = (ng, len(shifts), len(t), len(grid))
    cap = 3 * np.median([r["response"] for r in rows if "response" in r])
    z = np.zeros(shape, "f")
    v = np.zeros(shape, "f")
    n = np.zeros(shape, "B")
    trials = []
    logs = []
    for key, sub in groupby(rows, key=lambda r: r["id"]):
        avail = [r for r in sub if "response" in r]
        if not avail:
            continue
        job = jobs[key]
        g = job["group"]
        xy, unit, err = curve(avail[0], job, grid, t, model, ctrl)
        assert err < 0.025, err
        ims = [np.load(D / "maps" / j["path"])["z"] for j in avail]
        weights = np.minimum(cap, [a["response"] for a in avail])
        center = []
        passes = 0
        for l in range(0, len(shifts), 16):
            idx = (g, slice(l, l + 16))
            u = shifts[l : l + 16, None, None]
            x = xy[None, :, :, 0] + unit[0] * u
            y = xy[None, :, :, 1] + unit[1] * u
            use = np.zeros(x.shape, bool)
            flux = np.zeros_like(x)
            wi = np.zeros_like(x)
            resp = np.zeros_like(x)
            for a, im, w in zip(avail, ims, weights):
                vals = at(im, [y, x], order=1, cval=np.nan)
                valid = np.isfinite(vals) & ~use
                flux[valid] = vals[valid]
                wi[valid] = w
                resp[valid] = a["response"]
                use |= valid
            n[idx] += use
            z[idx] += np.clip(flux, -4, 4) * wi
            v[idx] += wi * wi
            if l == 0:
                passes = use[0].mean()
            center.append(
                np.stack([f[:, 10, len(grid) // 2] for f in [flux, wi, resp]])
            )
        trials.append((g, np.concatenate(center, axis=1)))
        logs.append(
            dict(
                id=key,
                group=g,
                max_interpolation=err,
                valid_fraction=passes,
                score=trials[-1][1][0, 0] if trials[-1][1][1, 0] > 0 else None,
            )
        )
        print(len(logs), key[:5], round(passes, 3), flush=True)

    def norm(z, v, n):
        raw = z / np.sqrt(v)
        keep = (n >= 5) & (n >= 0.5 * np.median(n, axis=0))
        raw[~keep] = np.nan
        med = np.nanmedian(raw[1:])
        sigma = mad(raw[1:])
        return (raw - med) / sigma, [med, sigma]

    joint, par0 = norm(z.sum(0), v.sum(0), n.sum(0))
    parts = []
    cal = []
    for a, b, c in zip(z, v, n):
        f, q = norm(a, b, c)
        parts.append(f)
        cal.append(q)
    parts = np.array(parts)
    valid = np.isfinite(joint) & np.all(np.isfinite(parts), axis=0)
    good = (joint >= 7) & ((parts >= 3).sum(0) >= 2) & valid
    mx = np.max(np.where(valid, joint, -999), axis=(1, 2))

    def stat(i, j):
        return dict(
            s=grid[j],
            t=t[i],
            z=safe(joint[0, i, j]),
            groups=safe(parts[:, 0, i, j]),
            n=n[:, 0, i, j],
            higher=sum(mx[1:] >= joint[0, i, j]),
        )

    i, j = np.unravel_index(
        np.argmax(np.where(valid[0], joint[0], -999)), valid.shape[1:]
    )
    out = dict(
        cap=cap,
        log=logs,
        cal=cal,
        normalization=par0,
        valid=valid.sum((1, 2)),
        pass_count=good.sum((1, 2)),
        maxima=mx,
        best=stat(i, j),
        center=stat(10, len(grid) // 2),
        old_peak=stat(10, np.argmin(abs(grid - 0.168))),
        shifts=shifts,
    )
    print(out["center"], out["best"], out["pass_count"][0])
    if ctrl:
        out["pipeline_control"] = bool(
            out["center"]["z"] > 4
            and min(out["center"]["groups"]) > 0
            and np.hypot(2 * grid[j], t[i]) < 1.0
        )
    else:
        # Keep the entire on-target surface plus the all-trials control maxima.
        np.savez_compressed(
            R / "surface.npz",
            s=grid,
            t=t,
            score=joint[0],
            season=parts[:, 0],
            count=n[:, 0],
            valid=valid[0],
        )
    out["transfer"] = transfer(trials, par0, cal)
    save("recover_" + tag, out)


def transfer(trials, total, cal):
    # Filtered response approximation with empirical Gaia stellar PSFs on offset tracks.
    def combine(sel, delta, params):
        signals, w, r = np.stack(
            [x[:, 1:] for group, x in trials if sel is None or sel == group], 1
        )
        s = np.sum(np.clip(signals + delta * r, -4, 4) * w, axis=0) / np.sqrt(
            np.sum(w * w, axis=0)
        )
        return (s - params[0]) / params[1]

    out = []
    for mag in [23.0, 24.0, 24.6, 25.0, 25.5]:
        scale = 10 ** (0.4 * (24.6 - mag))
        z = combine(None, scale, total)
        g = np.array([combine(i, scale, p) for i, p in enumerate(cal)])
        n = (g >= 3).sum(0) >= 2
        out.append(
            dict(
                mag=mag,
                median=np.nanmedian(z),
                seasons=np.nanmedian(g, axis=1),
                below7=sum(z < 7),
                split_loss=sum((z >= 7) & ~n),
                passed=sum((z >= 7) & n),
                invalid=sum(~np.isfinite(z)),
            )
        )
    return out


if __name__ == "__main__":
    run(cmd[0] == "control")
