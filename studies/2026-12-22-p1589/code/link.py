from predict import *
from vet import groups
from astropy.coordinates import get_body_barycentric_posvel


def elem(p):
    a, e, i, q, Q = elements(physical(p), t0)
    st = physical(p)
    sun, vel = get_body_barycentric_posvel("sun", Time(t0, format="jd", scale="tdb"))
    eps = np.radians(23.439291111)
    rot = np.array(
        [[1, 0, 0], [0, np.cos(eps), np.sin(eps)], [0, -np.sin(eps), np.cos(eps)]]
    )
    x = rot @ (st[:3] - sun.xyz.to_value(u.au))
    v = rot @ (st[3:] - vel.xyz.to_value(u.au / u.d))
    h = np.cross(x, v)
    n = np.cross([0, 0, 1], h)
    E = np.cross(v, h) / GM - x / np.linalg.norm(x)
    omega = np.arctan2(np.cross(n, E) @ h / np.linalg.norm(h), n @ E)
    node = np.arctan2(n[1], n[0])
    EA = np.arctan2(x @ v / np.sqrt(GM * a), 1 - np.linalg.norm(x) / a)
    M = EA - e * np.sin(EA)
    return np.r_[a, e, i, q, Q, np.degrees([node, omega, M]) % 360]


def augment(z, gr):
    L = linear(z, elem, False)
    z.update(
        element_order=["a", "e", "i", "q", "Q", "node", "omega", "M"],
        elements=elem(z["p"]),
        sigmas=np.linalg.norm(L, axis=1),
        element_cov=L @ L.T,
        epoch_tdb=t0,
        subaru_res_en=[residual(fn(z["p"]), obs)[0] for fn, obs, sig in gr],
        vis_res_en=(modern(z["p"][:5], z["p"][5] / K) - y)[:-1],
    )
    return z


def profiles(z, gr):
    # Use the RV projection of the principal direction. Refit the other five coordinates.
    w, v = np.linalg.eigh(z["cov"])
    D = v[:, -1] * np.sqrt(w[-1])
    if D[5] < 0:
        D = -D

    def one(s):
        guess = z["p"] + D * s

        def fun(q):
            p = np.r_[q, guess[5]]
            return np.concatenate(
                [short(p)]
                + [(residual(fn(p), obs) / sig).ravel() for fn, obs, sig in gr]
            )

        sol = least_squares(fun, guess[:5], x_scale="jac", method="lm")
        p = np.r_[sol.x, guess[5]]
        return dict(s=s, p=p, chi=sol.fun @ sol.fun, el=elements(physical(p), t0))

    return [one(s) for s in np.linspace(-3.44, 3.44, 87)]


if __name__ == "__main__":
    train = load(O / "training.json")
    h = load(O / "hold.json")[0]
    pred = load(O / "prediction.json")
    off = np.array(h["psf"]["params"][:2])
    delta = np.linalg.norm(off)
    mah = np.sqrt(
        off
        @ np.linalg.solve(np.array(pred["covariance_en"][0]) + 0.25**2 * np.eye(2), off)
    )
    dv = np.linalg.norm(np.array(h["measured_rate"]) - h["rate"])
    sc = h["scores"]
    ok = (
        sc[0]["z"] >= 5
        and min(r["z"] for r in sc[1:]) >= 3
        and sc[0]["p"] < 0.01
        and 0.6 <= h["psf"]["params"][3] <= 1.6
        and mah <= 3.44
        and 23.8 <= h["psf"]["mag"] <= 26.3
        and dv <= 0.3
    )
    print("test", ok, delta, mah, dv, [r["z"] for r in sc], sc[0]["p"])
    dump(
        O / "validation.json",
        dict(numerical_pass=ok, offset=delta, mahalanobis=mah, dv=dv),
    )
    if not ok:
        sys.exit(1)
    rows = [h] + train
    gr = groups(rows)
    p = load(O / "fit_train.json")["p"]
    z = augment(solve(p, gr), gr)
    dump(O / "fit_link.json", z)
    print(z["elements"], z["sigmas"], z["p"], z["p5_res"], z["chi2"])
    alts = {}
    for label, gs, sd, S in [
        ("include_P5", gr, 0.2, cov),
        ("double_HSC", groups(rows, 0.16), None, cov),
        ("large_VIS", gr, None, problem(0.025)[3]),
    ] + [(f"omit_{14+i}", gr[:i] + gr[i + 1 :], None, cov) for i in range(4)]:
        alts[label] = augment(solve(z["p"], gs, sd, S), gs)
    dump(O / "sensitivity.json", alts)
    dump(O / "profile.json", profiles(z, gr))
    te, _, _, _, sig, _, _ = inputs()
    with (O / "astrometry.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            "instrument group mjd_utc ra_deg dec_deg sigma_ind_arcsec group_floor_arcsec model_minus_obs_e_arcsec model_minus_obs_n_arcsec".split()
        )
        for d, r, e, b in zip(te.mjd, pts, sig, z["vis_res_en"]):
            w.writerow(["VIS", r["obs"], d, r["ra"], r["dec"], e, 0.01, *b])
        for r, b in zip(rows, z["subaru_res_en"]):
            w.writerow(
                [
                    "HSC",
                    Time(r["mjd"], format="mjd").isot[:10],
                    r["mjd"],
                    *r["psf"]["radec"],
                    0.08,
                    0,
                    *b,
                ]
            )
