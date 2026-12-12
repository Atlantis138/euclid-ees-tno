from paired import *
from scipy.ndimage import maximum_filter

out = []
for i in ids:
    A = prepare(i, "R")
    t = Time([r[0] for r in A], format="mjd")
    k = i // 3 * 2
    coords = propagate(g["s"][k : k + 1], t0, t)[0]
    for sign in [1, -1]:
        x, y = np.meshgrid(np.arange(-247, 248), np.arange(-247, 248))
        S = []
        for j, (day, z, w) in enumerate(A):
            delta = (
                w.all_world2pix(coords[j : j + 1], 0)[0]
                - w.all_world2pix(coords.mean(0)[None, :], 0)[0]
            )
            u, v = (np.array(z.shape[::-1]) - 1) * 0.5 + sign * delta
            S.append(map_coordinates(z, [v + y, u + x], order=1, cval=np.nan))

        def norm(S):
            v = np.array(S)
            n = np.isfinite(v).sum(0)
            a = np.where(
                n >= len(v) * 0.6, np.nansum(np.clip(v, -5, 5), 0) / np.sqrt(n), np.nan
            )
            return (a - np.nanmedian(a)) / mad(a)

        z = norm(S)
        m = len(S) // 2
        b = np.min([norm(P) for P in (S[:m], S[m:], S[::2], S[1::2])], axis=0)
        ok = (b >= 4) & (z >= 8) & (maximum_filter(np.nan_to_num(z), 13) == z)
        p = np.argwhere(ok)
        out.append(
            dict(
                i=i,
                sign=sign,
                n=len(p),
                max=float(np.nanmax(z)),
                valid=int(np.isfinite(b + z).sum()),
                points=[
                    [
                        int(x[a, c]),
                        int(y[a, c]),
                        round(float(z[a, c]), 2),
                        round(float(b[a, c]), 2),
                    ]
                    for a, c in p
                ],
            )
        )
        print(i, sign, len(p), flush=True)
    json.dump(out, open("results/solo.json", "w"))
