from maps import *
from astropy.io import fits

Z = json.load(open("results/itf.json"))[0]
for f in sorted(Path("/tmp/hsc583/exactZ").glob("*.fits")):
    h = fits.open(f)
    d = Time(h[0].header["DATE-AVG"], scale="tai").utc.mjd
    x, y = WCS(h[1].header).all_world2pix(
        7.90129 - 3.056 * (d - 58779.30726) * 24 / 3600 if d > 58778 else 7.90129,
        0.786694 - 1.13 * (d - 58779.30726) * 24 / 3600 if d > 58778 else 0.786694,
        0,
    )
    a = h[1].data.astype(float)
    a -= np.nanmedian(a)
    z = gaussian_filter(np.nan_to_num(a), 2)
    noise = mad(z)
    z /= noise
    print(
        f.stem,
        d,
        round(float(map_coordinates(z, [[y], [x]], order=1)[0]), 1),
        np.round(np.nanmedian(z), 2),
    )
