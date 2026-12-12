from paired import *
from refit import fit

A = prepare(0, "R")
t = Time([r[0] for r in A], format="mjd")
coords = propagate(g["s"][0:1], t0, t)[0]
points = []
X, Y = np.meshgrid(np.arange(-15, 16), np.arange(-15, 16))
images = []
for j, (day, z, w) in enumerate(A):
    delta = (
        w.all_world2pix(coords[j : j + 1], 0)[0]
        - w.all_world2pix(coords.mean(0)[None, :], 0)[0]
    )
    u, v = (np.array(z.shape[::-1]) - 1) * 0.5 + delta + [46, -225]
    q = map_coordinates(z, [Y + v, X + u], order=1, cval=np.nan)
    images.append(q)
    points.append(w.all_pix2world([[u, v]], 0)[0])
    print(day, round(float(q[15, 15]), 2), np.round(points[-1], 6), flush=True)
fig, ax = plt.subplots(1, 3, figsize=(9, 3))
for b, h in zip([images, images[:6], images[6:]], ax):
    h.imshow(np.nanmean(b, 0), vmin=-2, vmax=4, origin="lower", cmap="gray")
    h.add_patch(plt.Circle((15, 15), 4, fill=False, color="orange"))
fig.savefig("results/solo.png")
for start in [0, 23]:
    r = fit(
        Time([t.mjd.mean()], format="mjd"), np.mean(points, 0)[None, :], start=start
    )
    print(r["chi2"], r["p"], r["el"], flush=True)
