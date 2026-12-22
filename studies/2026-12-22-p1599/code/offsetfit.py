"""Conditional sensitivity using the means of predicted displacements, not per-frame centroids."""

from robust import *
from orbits import early_groups
import multiprocessing as mp


def full_elements(p):
    s = physical(p)
    epoch = Time(t0, format="jd", scale="tdb")
    sun = get_body_barycentric("sun", epoch).xyz.to_value(u.au)
    v_s = (
        get_body_barycentric("sun", epoch + 0.01 * u.d)
        - get_body_barycentric("sun", epoch - 0.01 * u.d)
    ).xyz.to_value(u.au) / 0.02
    eps = np.radians(23.439291111)
    rot = np.array(
        [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
    )
    x = rot @ (s[:3] - sun)
    v = rot @ (s[3:] - v_s)
    h = np.cross(x, v)
    ev = np.cross(v, h) / GM - x / np.linalg.norm(x)
    n = np.cross([0, 0, 1], h)
    norm = np.linalg.norm

    def angle(a, b):
        return np.arctan2(np.cross(a, b) @ h / norm(h), a @ b) % (2 * np.pi)

    w = angle(n, ev)
    node = np.arctan2(n[1], n[0]) % (2 * np.pi)
    nu = angle(ev, x)
    e = norm(ev)
    E = np.arctan2(np.sqrt(1 - e * e) * np.sin(nu), e + np.cos(nu))
    M = (E - e * np.sin(E)) % (2 * np.pi)
    return np.r_[elements(s, t0), np.rad2deg([node, w, M])]


def make():
    rows = load(O / "jobs_old.json") + entries()
    z = (
        load(O / "other939.json")["decam"]["old"]["values"]
        + load(O / "post.json")["per_frame"]
    )
    centers = load(O / "season_centers.json")
    groups = {}
    summary = {}
    for k in list(centers)[1:-1]:
        meta = centers[k]
        vis = []
        for r, s in zip(rows, z):
            if s is None or abs(s) > 4 or r["md5sum"] not in meta["ids"]:
                continue
            year = r["dateobs_center"][:4]
            if (
                "2013–18" if year < "2019" else "2024–25" if year >= "2024" else year
            ) != k:
                continue
            with fits.open(W / r["files"][0]) as hd:
                h = hd[0].header
                t = Time(h["DATE-OBS"]).jd + h["EXPTIME"] / 172800.0
            vis.append((t, settings["weights"][r["ifilter"][0]], r["md5sum"]))
        assert len(vis) == meta["n"]
        fn = [track(Time([r[0]], format="jd"), W84) for r in vis]
        weight = np.array([r[1] for r in vis])
        ref = np.vstack([g(p0) for g in fn])

        def offset(p, fn=fn, ref=ref, w=weight):
            pred = np.vstack([g(p) for g in fn])
            return np.average(residual(pred, ref), axis=0, weights=w)[None] / 3600

        groups[k] = (
            offset,
            np.array([meta["offset_en"]]) / 3600,
            meta["sigma"] / meta["fixed"],
        )
        summary[k] = dict(
            visits=vis, offset=meta["offset_en"], sigma=max(0.2, groups[k][-1])
        )
    return groups, summary


def fitone(job):
    label, floor, skip = job
    gr = hs[:1] if skip == "2017" else hs[:]
    gr.extend(
        (fn, obj, max(floor, err))
        for k, (fn, obj, err) in dec.items()
        if skip not in (k, "all")
    )
    r = solve(p0, gr)
    p = r["p"]
    r["predictions"] = {k: fn(p)[0] * 3600 for k, (fn, _, _) in dec.items()}
    r["elements"] = full_elements(p)
    d = np.linalg.cholesky(r["cov"]).T
    r["element_sigma"] = np.sqrt(
        np.sum(
            [
                ((full_elements(p + 0.01 * v) - full_elements(p - 0.01 * v)) / 0.02)
                ** 2
                for v in d
            ],
            axis=0,
        )
    )
    r["sigma"] = np.sqrt(np.diag(r["cov"]))
    r["max_sigma_hsc"] = np.max(np.abs(r["z"][20:24]))
    print(
        label,
        r["converged"],
        np.round(
            [
                r["chi2"],
                r["dof"],
                *r["p"][4:],
                r["el"][0],
                r["element_sigma"][0],
                r["maxz"],
            ],
            5,
        ),
        flush=True,
    )
    return label, r


if __name__ == "__main__":
    p0 = locked()
    hs = early_groups()
    dec, vis = make()
    jobs = [("retained", 0.2, ""), ("larger", 0.4, "")] + [
        ("drop_" + k, 0.2, k) for k in [*dec, "2017", "all"]
    ]
    with mp.get_context("fork").Pool(3) as pool:
        out = dict(pool.map(fitone, jobs))
    dump(
        O / "offsetfit.json",
        clean(
            dict(
                epoch_tdb=t0,
                ordering=[
                    "a_au",
                    "e",
                    "i_deg",
                    "q_au",
                    "Q_au",
                    "node_deg",
                    "omega_deg",
                    "M_deg",
                ],
                groups=vis,
                fits=out,
            )
        ),
    )
