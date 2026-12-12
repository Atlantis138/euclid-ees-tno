from refit import *
from scipy.ndimage import map_coordinates

t = Time([58758.36], format="mjd")
for i, r in enumerate(json.load(open("results/joint.json"))[:2]):
    p = np.array(r["p"])
    c = np.array(r["cov"])

    def phys(z):
        return np.concatenate(state(z[:5], z[5] / 1731.457))

    dp = np.diag([0.0002, 0.0002, 0.00002, 0.00002, 0.0001, 0.00005])
    q = propagate(
        np.array([phys(p)] + [phys(p + d) for d in dp] + [phys(p - d) for d in dp]),
        t0,
        t,
    )[:, 0]
    J = ((q[1:7] - q[7:]) * 3600 / dp.diagonal()[:, None] / 2).T
    V = J @ c @ J.T + 0.25**2 * np.eye(2)
    print(i, np.sqrt(np.linalg.eigvalsh(V)), flush=True)
    A = np.load("/tmp/hs" + str(i) + ".npy")

    def norm(S):
        a = np.nanmean(S, 0)
        a[np.isfinite(S).sum(0) < len(S) * 0.6] = np.nan
        return (a - np.nanmedian(a)) / (1.4826 * np.nanmedian(abs(a - np.nanmedian(a))))

    y, x = np.indices(A.shape[1:]) - 170
    xy = np.array([-x * 0.168, y * 0.168])
    inside = np.einsum("ijk,il,ljk->jk", xy, np.linalg.inv(V), xy) < 3.44**2
    a, b, d = [norm(S) for S in (A, A[::2], A[1::2])]
    valid = inside & np.isfinite(a + b + d)
    print(
        inside.sum(),
        valid.sum(),
        np.nanmax(np.where(valid, a, np.nan)),
        ((a >= 7) & (b >= 3) & (d >= 3) & valid).sum(),
    )
