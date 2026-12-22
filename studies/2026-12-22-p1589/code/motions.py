"""Dense grid of physically predicted topocentric displacements over the HSC field."""

from family import *
from scipy.interpolate import LinearNDInterpolator

if __name__ == "__main__":
    dates = Time(
        [
            f"2020-10-{d}T{h}:00"
            for d in [15, 16, 17]
            for h in ["10", "11", "12", "13", "14"]
        ]
    )
    g = load(O / "family.json")["grid"]
    a = np.array([r["p"] for r in g if 31 <= r["p"][4] <= 80])
    b = predict(a, dates)
    x, y = np.meshgrid(np.arange(32, 78, 0.06), np.arange(-6, 6, 0.20))
    dv = np.c_[x.ravel(), y.ravel()]
    ip = LinearNDInterpolator(a[:, 4:], np.c_[a[:, :4], b.reshape(len(a), -1)])
    good = ip(dv)
    mask = np.isfinite(good[:, 0])
    aa = np.c_[good[mask, :4], dv[mask]]
    bb = good[mask, 4:].reshape(-1, len(dates), 2)
    np.savez(W / "motion.npz", p=aa, sky=bb, dates=dates.mjd)
    print(aa.shape)
