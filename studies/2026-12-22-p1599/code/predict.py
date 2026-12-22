from associate import *


def prediction(f, tm, site=SUBARU):
    p = np.array(f["p"])
    fn = track(Time([tm - 0.08, tm, tm + 0.08], format="mjd"), site)
    sky = fn(p)
    vel = residual(sky[2:], sky[:1])[0] / 3.84
    dp = np.diag([2e-5, 2e-5, 2e-6, 2e-6, 1e-5, 1e-5])
    jac = np.column_stack(
        [residual(fn(p + d), fn(p - d))[1] / (2 * d.max()) for d in dp]
    )
    cov = jac @ np.array(f["cov"]) @ jac.T
    val, vec = np.linalg.eigh(cov + 0.25**2 * np.eye(2))
    return dict(
        mjd=tm, sky=sky[1], v=vel, cov=cov, axes=3.44 * np.sqrt(val), vec=vec, p=p
    )


if __name__ == "__main__":
    r = load(O / "fitsT+0.json")[0]
    assert r["id"] == "T+0_69"
    out = {}
    for k in ["noP5", "withP5"]:
        out[k] = [prediction(r[k], d) for d in [58788.37, 59138.42, 60829.41]]
        for z in out[k]:
            print(k, z["mjd"], z["sky"], z["axes"])
    dump(O / "prediction.json", out)
