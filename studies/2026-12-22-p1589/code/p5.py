from family import *
from chip import find_ccd, HOST
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import gaussian_filter as gf, map_coordinates as at
import warnings

warnings.filterwarnings("ignore")
jobs = sorted(
    [
        r
        for r in load(P / "results/noir.json")
        if r["OBJECT"] == "P5_color" and r["ifilter"][0] in "ri"
    ],
    key=lambda r: r["mjd"],
)


def run(r):
    key = r["md5sum"]
    h = load(
        fetch(
            "decam/" + key + ".json",
            HOST + "/api/header/" + key + "/",
            params={"format": "json"},
        )
    )
    chips = find_ccd(
        h,
        dict(
            ra_deg=ra,
            dec_deg=de,
            operational_major_arcsec=0,
            alternate_radec_deg={"a": [ra, de]},
        ),
        0,
    )
    if not chips:
        return
    chip = chips[0]
    f = fetch(
        f"decam/{key}-{chip['hdu']}.fits",
        HOST + "/api/retrieve/" + key + "/",
        params={"hdus": "0," + str(chip["hdu"])},
    )
    with fits.open(f) as hd:
        w = WCS(hd[1].header)
        jd = Time(hd[0].header["DATE-OBS"]).jd + float(hd[0].header["EXPTIME"]) / 172800
        x, y = w.all_world2pix(ra, de, 0)
        i, j = max(0, int(x) - 320), max(0, int(y) - 320)
        data = hd[1].data[j : j + 640, i : i + 640].astype(float)
        sig = np.clip(hd[1].header.get("FWHM", 4), 3, 9) / 2.355
    data = np.nan_to_num(data - np.nanmedian(data))
    z = gf(data, sig) - gf(data, 13)
    u, v = w.all_world2pix(
        ra + (X + vel[0] * (jd - tref) * 24) / (3600 * np.cos(np.deg2rad(de))),
        de + (Y + vel[1] * (jd - tref) * 24) / 3600,
        0,
    )
    a = at(z, [v - j, u - i], order=1, cval=np.nan)
    return dict(
        id=key,
        band=r["ifilter"][0],
        jd=jd,
        hdu=chip["hdu"],
        xy=[float(x), float(y)],
        fwhm=sig * 2.355,
    ), norm(a)


def norm(a):
    b = a - np.nanmedian(a)
    return b / (1.4826 * np.nanmedian(abs(b)))


grid = np.arange(-260, 261) * 0.2
X, Y = np.meshgrid(grid, grid)
out = {}
fig, ax = plt.subplots(2, 4, figsize=(10, 5), layout="constrained")
for ix, name in enumerate(["P1-570", "P1-589"]):
    r = next(q for q in load(A / "data/decam_phase2.json")["rows"] if q["name"] == name)
    ra, de = r["ra"], r["dec"]
    a = next(q for q in ar["tracks"] if q["name"] == name)
    m = np.array(a["stack_points"])
    vel = np.polyfit((m[:, 0] - tref) * 24, m[:, 1:] * [3580, 3600], 1)[0]
    results = list(Pool(4).map(run, jobs))
    info, data = zip(*[x for x in results if x])
    data = np.array(data)
    out[name] = dict(
        frames=info,
        velocity=vel,
        original={k: r[k] for k in ["ra", "dec", "snr", "delta", "vis", "fap"]},
        tests={},
    )
    sel = np.arange(len(data))
    for k, ids in enumerate(
        [
            sel,
            sel[:4],
            sel[4:],
            sel[::2],
            sel[1::2],
            *[np.where([r["band"] == b for r in info])[0] for b in "ri"],
        ]
    ):
        z = norm(np.nanmean(data[ids], 0))
        x, y = np.meshgrid(np.arange(-12, 13) * 0.05, np.arange(-12, 13) * 0.05)
        local = (
            at(z, [260 + y / 0.2, 260 + x / 0.2], order=3, prefilter=True)
            if np.isfinite(z).all()
            else at(np.nan_to_num(z), [260 + y / 0.2, 260 + x / 0.2], order=3)
        )
        p = np.unravel_index(local.argmax(), x.shape)
        sky = z[np.isfinite(z) & (X * X + Y * Y > 25)]
        tag = ["all", "first", "last", "odd", "even", "r", "i"][k]
        out[name]["tests"][tag] = dict(
            fixed=z[260, 260],
            peak=local[p],
            offset=[x[p], y[p]],
            fraction=np.mean(sky >= z[260, 260]),
        )
        if k in (0, 1, 2, 5):
            a = ax[ix, [0, 1, 2, 5].index(k)]
            a.imshow(z[235:286, 235:286], origin="lower", cmap="gray", vmin=-2, vmax=5)
            a.set_title(f"{name} {tag} {z[260,260]:.2f}")
            a.axis("off")
            a.add_patch(plt.Circle((25, 25), 5, fill=False, color="orange"))
    print(name, out[name]["tests"], flush=True)
    dump(O / "p5.json", out)
fig.savefig(O / "p5.png", dpi=145)
