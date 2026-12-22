"""HSC-only retrospective prediction with topocentric reflex and no VIS priors."""

from common import *
from astropy.coordinates import get_body_barycentric_posvel
from fit import *
from stack import scale


def local(rows, exclude=0, sigma=0.08):
    train = [r for i, r in enumerate(rows) if i != exclude]
    data = train + [rows[exclude]]
    h = np.array([r["psf"]["radec"] for r in data])
    tm = Time([r["mjd"] for r in data], format="mjd")
    x = vector(*h[1])
    east = vector(h[1, 0] + 90, 0)
    B = np.stack([east, np.cross(x, east)], axis=-1)
    dirs = vector(*h.T)
    slope = (dirs @ B) / (dirs @ x)[:, None]
    ob = topocenter(tm, SUBARU)
    sun, vel = get_body_barycentric_posvel("sun", tm[1])
    t = tm.tdb.jd - tm.tdb.jd[1]

    def av(deg):
        A = np.vander(t, N=deg + 1, increasing=True)
        w = A[-1] @ np.linalg.pinv(A[:-1])
        err = w @ ((h[:-1] - h[-1]) * scale(h[1]))
        return dict(
            weights=w,
            error=err,
            miss=np.linalg.norm(err),
            sd=sigma * np.sqrt(1 + w @ w),
        )

    def reflex(d):
        depth = d + (ob[1] - ob) @ x
        t_em = t - (depth - d) / C
        R = slope * depth[:, None] + ob @ B
        A = np.c_[np.ones(len(h)), t_em]
        F = np.linalg.pinv(A[:-1])
        beta = F @ R[:-1]
        w = A[-1] @ F
        wt = w * depth[:-1] / depth[-1]
        err = (w @ R[:-1] - R[-1]) / depth[-1] * 206264.806247
        speed = np.linalg.norm(beta[1] - vel.xyz.to_value(u.au / u.d) @ B)
        escape = np.sqrt(
            2 * GM / np.linalg.norm(d * x + ob[1] - sun.xyz.to_value(u.au))
        )
        chi = np.sum(
            ((A[:-1] @ beta - R[:-1]) / depth[:-1, None] * 206264.806247 / sigma) ** 2
        )
        return dict(
            distance=d,
            miss=np.linalg.norm(err),
            error=err,
            sd=sigma * np.sqrt(1 + wt @ wt),
            training_chi=chi,
            speed=speed * K,
            escape=escape * K,
            possible=bool(speed < escape),
        )

    values = [reflex(d) for d in np.arange(20.0, 100.01, 0.25)]
    allowed = [r for r in values if r["possible"]]
    out = dict(held_mjd=tm[-1].mjd, linear=av(1), reflex=values)
    if len(h) > 3:
        out["quadratic"] = av(2)
    print(tm[-1].mjd, out.get("quadratic"), len(allowed))
    if allowed:
        out.update(
            interval=[allowed[0]["distance"], allowed[-1]["distance"]],
            miss_bounds=[f(r["miss"] for r in allowed) for f in [min, max]],
        )
        print(out["interval"], out["miss_bounds"])
    print(values[120])
    return out


if __name__ == "__main__":
    c = local(read("control_vet"))
    assert min(q["miss"] for q in c["reflex"] if q["possible"]) < 0.5
    a = local(read("hold") + read("training"))
    save("local", dict(control=c, target=a))
