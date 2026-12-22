from base import *
from astropy.io import fits
from astropy.wcs import WCS
from astropy.time import Time
import warnings

warnings.filterwarnings("ignore", category=Warning, module="astropy")


def head(vc):
    v, c = vc
    try:
        f = fetch(f"heads/{v['visit']}-{c}", url(v, c), (0, 28800), "HSCLA")
        with fits.open(f) as hd:
            h = hd[0].header
            w = WCS(hd[1].header)
            return dict(
                visit=v["visit"],
                ccd=c,
                exp=h["EXPTIME"],
                mjd=Time(h["DATE-AVG"], scale="tai").utc.mjd,
                field=h["OBJECT"],
                band=h["FILTER01"],
                center=w.all_pix2world([[1024, 2088]], 0)[0],
                corners=w.calc_footprint(),
            )
    except Exception as e:
        print("header failed", v["visit"], c, str(e)[:120], flush=True)


def full(vc):
    v, c = vc
    try:
        f = fetch(f"corr/{v['visit']}-{c}.fits", url(v, c), auth="HSCLA", timeout=160)
        print(f.name, f.stat().st_size, flush=True)
    except Exception as e:
        print(str(e)[:120], flush=True)


def anchors(north, d):
    return [r for r in visits(north) if int(r["date_obs"][-2:]) == d]


if __name__ == "__main__":
    if cmd[0] == "map":
        v = anchors(True, 15)[0]
        a = [x for x in Pool(8).map(head, [(v, c) for c in v["ccds"]]) if x]
        dump(O / "layout.json", a)
        print(len(a))
        print(
            [
                (r["ccd"], r["center"])
                for r in a
                if np.linalg.norm(r["center"] - [10.697, 6.225]) < 0.26
            ]
        )
    elif cmd[0] == "get":
        tasks = []
        for arg in cmd[1:]:
            day, *cc = arg.split(",")
            for v in anchors(not day.startswith("k"), int(day[-2:])):
                for c in cc:
                    if c in v["ccds"]:
                        tasks.append((v, c))
        list(Pool(5).map(full, tasks))
