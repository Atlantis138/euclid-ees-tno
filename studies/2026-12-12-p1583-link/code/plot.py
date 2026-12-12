from shift import *
from matplotlib.patches import Circle

A = {
    r["dateobs_center"]: r
    for r in list(jobs.values()) + json.load(open("results/extra.json"))
    if r["OBJECT"] == "P5_color"
}
dates = Time([r["mjd"] for r in A.values()] + [60309.064210046], format="mjd")
dyn = list(prepare_dynamics(t0, dates))
dyn[-1] = topocenter(dates, W84)
pos = propagate(g["s"][23:24], t0, dates, dynamics=dyn)[0]
x, y = np.meshgrid(np.linspace(-45, 45, 451), np.linspace(-45, 45, 451))
fig, axes = plt.subplots(2, 4, figsize=(12, 6.6))
stack = []
for ax, f in zip(axes[0], "griz"):
    b = []
    for j, r in enumerate(A.values()):
        if r["ifilter"][0] != f:
            continue
        u, v = (pos[j] - pos[-1]) * [3582, 3600]
        z = getmap(r)["z"]
        b.append(
            map_coordinates(z, [(y + 70 + v) / 0.263, (x + 70 + u) / 0.263], order=1)
        )
    if f in "gz":
        stack.extend(b)
    a = np.nanmean(b, 0)
    a = (a - np.nanmedian(a)) / mad(a)
    print(f, len(b), a[225, 225])
    ax.imshow(
        a, origin="lower", extent=(-45, 45, -45, 45), cmap="gray", vmin=-2, vmax=5
    )
    ax.add_patch(Circle((0, 0), 1.3, fill=False, color="orange"))
    ax.set(xlim=(-5, 5), ylim=(-5, 5), title=f"DECam   {f}   /   {len(b)} frames")
a = np.mean(stack, 0)
print("gz combined", (a[225, 225] - np.median(a)) / mad(a))
for ax, f in zip(axes[1], sorted(Path("/tmp/hsc583/exactZ").glob("warp-186*.fits"))):
    h = fits.open(f)
    t = Time(h[0].header["DATE-AVG"], scale="tai").utc
    x, y = WCS(h[1].header).all_world2pix(7.90129, 0.786694, 0)
    u, v = -3.056 * (t.mjd - 58779.30726) * 24, -1.13 * (t.mjd - 58779.30726) * 24
    b = h[1].data.astype(float)
    b = gaussian_filter(np.nan_to_num(b - np.nanmedian(b)), 1)
    ax.imshow(b / mad(b), origin="lower", cmap="gray", vmin=-2, vmax=7)
    ax.add_patch(
        Circle((x - u / 0.168, y + v / 0.168), 1.1 / 0.168, fill=False, color="orange")
    )
    ax.set(
        xlim=(x - 18, x + 43),
        ylim=(y - 35, y + 26),
        title="HSC z   /   " + t.isot[11:19],
    )
for ax in axes.flat:
    ax.axis("off")
fig.suptitle(
    "P1-583 field on 2023 Dec 31 (top) and H451856 on 2019 Oct 23 (bottom)\nSeparate detections, linkage unresolved",
    fontsize=14,
)
fig.subplots_adjust(
    left=0.02, right=0.98, top=0.84, bottom=0.025, hspace=0.25, wspace=0.06
)
fig.savefig("results/fields.png", dpi=145)
