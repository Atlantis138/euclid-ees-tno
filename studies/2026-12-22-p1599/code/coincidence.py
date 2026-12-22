"""Post-hoc 2017 association test. Fixed parameter from 70fd390."""

from earlytest import *
from identity import query
from auxiliary import download
from scipy.interpolate import CubicSpline


def state_at(s=-0.868):
    p = load(O / "profile.json")
    return CubicSpline([r["s"] for r in p], [r["p"] for r in p])(s)


def positions():
    z = load(O / "earlyplan.json")[0]
    assert z["key"] == "D57992RSSP_128296"
    old = [
        q
        for q in load(O / "jobs_old.json")
        if q["dateobs_center"].startswith("2017-08")
    ]
    t = np.r_[z["r"]["mjd"], [v["mjd"] for v in old]]
    obs = np.array(
        [
            track(Time([d], format="mjd"), SUBARU if i == 0 else W84)(state_at())[0]
            for i, d in enumerate(t)
        ]
    )
    return z, old, t, obs


def backgrounds():
    z, old, t, obs = positions()
    print(t, obs, flush=True)
    tasks = []
    for i in (0, 1, 2):
        for b in ["G", "Z", "I"]:
            tasks.append(("bg%d" % i + b, *obs[i], 15, b, True))
    out = list(Pool(3).map(warp, tasks))
    dump(O / "bg17.json", out)
    q = query(("Aug17", dict(mjd=t[0], psf=dict(radec=obs[0])), "sky"))
    dump(O / "identify17.json", q)


if __name__ == "__main__":
    backgrounds()
