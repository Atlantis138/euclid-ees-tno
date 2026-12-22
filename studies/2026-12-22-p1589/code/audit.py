from family import *
from astropy.coordinates import get_sun
from astropy.wcs import WCS
from astropy.io import fits
import warnings

warnings.filterwarnings("ignore")
vis = load(O / "vis.json")
coverage = load(O / "coverage.json")
te, td, ra, de, sig, group, peak = inputs()
h = (te.jd - te.jd.mean()) * 24
sun = get_sun(te.mean()).cartesian.xyz.value
anti = -sun @ tan / np.linalg.norm(sun @ tan)


def curvature(z, hh, S):
    def row(i):
        return np.c_[np.ones_like(hh), hh]

    M = np.zeros((len(hh), 2, 5))
    M[:, 0, 0:2] = M[:, 1, 2:4] = row(0)
    M[:, :, 4] = hh[:, None] ** 2 * anti / 2
    L = cholesky(np.kron(S, np.eye(2)), lower=True)
    X = np.linalg.solve(L, M.reshape(-1, 5))
    b = np.linalg.solve(L, z.ravel())
    coef = np.linalg.lstsq(X, b, rcond=None)[0]
    err = np.sqrt(np.linalg.inv(X.T @ X).diagonal())
    return dict(
        theta=coef,
        sigma=err,
        chi2=np.sum((X @ coef - b) ** 2),
        k_snr=coef[-1] / err[-1],
        range_at_archive_C=t["fit"]["C"] / coef[-1],
    )


def cut(k):
    z = np.load(W / (k + ".npz"))
    a, r, b = z["ar"]
    i, j = int(round(float(z["x"]))), int(round(float(z["y"])))
    sl = np.s_[j - 10 : j + 11, i - 10 : i + 11]
    return (a[sl] - np.median(a[sl])) / r[sl]


out = dict(
    archive=t["fit"],
    n_used=len(pts),
    control_offsets=[p[7:9] for p in load(O / "controls.json")["data"]],
    archived=curvature(y[:-1], h, np.diag(sig**2)),
    common=curvature(y[:-1], h, cov[:-1, :-1]),
    groups={},
    frames=[],
)
rows = [
    p
    for p in vis["data"]
    if not p[0].startswith("sky") and p[3] == p[4] == 0 and p[0].endswith("L")
]
diff = []
for k, _, m, _, _, sn, sn2, dx, dy, r, d in rows:
    jd = coverage[k]["jd"]
    a = min(pts, key=lambda p: abs(p["jd"] - jd))
    delta = None
    if abs(a["jd"] - jd) < 1e-6:
        delta = ([r, d] - np.array([a["ra"], a["dec"]])) * [3577450, 3600000]
        diff.append(delta)
    out["frames"].append(dict(id=k, jd=jd, offset_mas=delta, margin=m))
out["offset_rms_mas"] = np.sqrt(np.mean(np.array(diff) ** 2, axis=0))
for label, sel in [
    ("all", rows),
    ("margin", [p for p in rows if p[2] > 25]),
    ("short", [p for p in vis["data"] if p[0].endswith("S") and p[3] == p[4] == 0]),
]:
    g = np.array([v[0][:5] for v in sel])
    hh = (np.array([coverage[p[0]]["jd"] for p in sel]) - te.jd.mean()) * 24
    z = vector(*np.array([v[-2:] for v in sel]).T) @ tan * AS
    S = np.diag([(0.187 / v[6]) ** 2 + 0.008**2 for v in sel]) + 0.01**2 * (
        g[:, None] == g
    )
    out["groups"][label] = curvature(z, hh, S)
sky = [p for p in vis["data"] if p[0].startswith("sky") and p[3] == 0]
out["static"] = dict(
    n=len(sky),
    aperture_sum_snr=sum(p[5] for p in sky) / np.sqrt(len(sky)),
    peak_single=max(p[5] for p in sky),
)
fig, ax = plt.subplots(2, 6, figsize=(12, 4.3), layout="constrained")
for a, p in zip(ax.flat, rows + [None]):
    if p:
        a.imshow(cut(p[0]), origin="lower", vmin=-2, vmax=5, cmap="gray")
        a.set_title(f"{p[0]}   {p[5]:.1f}", fontsize=10)
    else:
        a.imshow(
            np.sum([cut(v[0]) for v in sky], axis=0) / np.sqrt(len(sky)),
            origin="lower",
            vmin=-2,
            vmax=5,
            cmap="gray",
        )
        a.set_title("Fixed P5 location", fontsize=10)
    a.axis("off")
fig.savefig(O / "vis.png", dpi=155)
dump(O / "audit.json", out)
print(out)
