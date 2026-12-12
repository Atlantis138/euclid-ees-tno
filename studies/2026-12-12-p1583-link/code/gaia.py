from local import *
from concurrent.futures import ThreadPoolExecutor
import time


def full(k, relax=False):
    m, i, x, y, e = loc[k]
    out = []
    for j in [0, 2]:
        p = W / f"{k}.full{j}"
        for retry in range(3):
            if p.exists():
                break
            try:
                a = (
                    17280
                    + (3 * i + j) * (8640 + ((2048 * 2066 * 4 + 2879) // 2880) * 2880)
                    + 8640
                )
                b = 2048 * 2066 * 4
                r = requests.get(
                    cov[k]["url"],
                    headers={"Range": f"bytes={a}-{a + b - 1}"},
                    timeout=80,
                )
                assert len(r.content) == b and r.headers["Content-Range"].startswith(
                    f"bytes {a}-"
                )
                p.write_bytes(r.content)
            except Exception as ex:
                print(type(ex))
                time.sleep(3**retry)
        if not p.exists():
            return [k, "unavailable"]
        out.append(np.fromfile(p, dtype=">i4" if j else ">f4").reshape(2066, 2048))
    im, flag = out
    w = WCS(fits.Header.fromstring((W / f"{k}.{3 * i}.0.8640").read_bytes().decode()))
    gaia = np.genfromtxt("/tmp/gaia_big.csv", delimiter=",", skip_header=1)
    gaia = gaia[np.isfinite(gaia[:, 2]) & (gaia[:, 4] > 16)]
    sky = gaia[:, :2] + gaia[:, 2:4] * 0.008 / [3582, 3600]
    pix = w.all_world2pix(sky, 0)
    residual = []
    for idx, (u, v) in enumerate(pix):
        if not (15 < u < 2032 and 15 < v < 2050):
            continue
        a, b = round(u), round(v)
        if np.any(
            flag[b - 2 : b + 3, a - 2 : a + 3]
            & ~((1 << 24) | ((1 << 18) if relax else 0))
        ):
            continue
        box = im[b - 12 : b + 13, a - 12 : a + 13].astype(float)
        xx, yy, _ = sep.winpos(box - np.median(box), [u - a + 12], [v - b + 12], 0.8)
        ra, de = w.all_pix2world(xx[0] + a - 12, yy[0] + b - 12, 0)
        diff = ([ra, de] - sky[idx]) * [3582000, 3600000]
        if np.linalg.norm(diff) < 100:
            residual.append(diff.tolist())
    return [
        k,
        len(residual),
        np.median(residual, axis=0).tolist() if residual else None,
        residual,
    ]


if __name__ == "__main__":
    q = "SELECT ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',12.817,5.741,0.10))"
    f = Path("/tmp/gaia_big.csv")
    if not f.exists():
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
            timeout=45,
        )
        r.raise_for_status()
        f.write_bytes(r.content)
    a = list(ThreadPoolExecutor(5).map(full, cats))
    json.dump(a, open("results/gaia.json", "w"))
    a = [full(k, True) for k in cats]
    json.dump(a, open("results/gaia18.json", "w"))
