from subextra import *
import shutil


def center(n):
    rvs = [r for r in load(O / "centers.json") if r["day"] == 58758]
    rv = np.clip(0.55 * n, rvs[0]["rv"], rvs[-1]["rv"])
    p = CubicSpline([q["rv"] for q in rvs], [q["state"] for q in rvs])(rv)
    coord = track(Time([58758.37], format="mjd"))(p)[0]
    return "T%+02d" % n, coord, p


def tile(n):
    name, coord, p = center(n)
    while (
        shutil.disk_usage(W).free < 1.35e9
        and not (W / "warp" / (name + ".tar")).exists()
    ):
        time.sleep(10)
    r = warp((name, *coord, 125, "R", False))
    r["state"] = p
    dump(O / (name + ".json"), r)


if __name__ == "__main__":
    system()
    for _ in Pool(2).map(tile, map(int, cmd)):
        pass
