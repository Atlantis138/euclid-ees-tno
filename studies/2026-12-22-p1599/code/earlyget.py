from earlier import *


def prepare(early):
    done = set()
    for z in early:
        b = z["band"]
        ssp = z["ssp"]
        day = int(z["r"]["mjd"])
        if (b, ssp, day) in done:
            continue
        done.add((b, ssp, day))
        a = np.array(z["pos"])
        shift = np.array(z["offset"])
        size = np.max(abs(shift[[0, -1]]))
        if size > 500:
            continue
        n = int(np.ceil(size / 96))
        for i, v in enumerate(np.linspace(-1 + 1 / n, 1 - 1 / n, n)):
            xy = CubicSpline(np.linspace(-1, 1, 87), a)(v)
            half = int(np.ceil(size / n + 57))
            key = z["key"] + "p" + str(i)
            yield (key, *xy, half, b, ssp)


def work(job):
    path = O / "early" / job[0]
    if not path.exists():
        dump(path, warp(job))


if __name__ == "__main__":
    (O / "early").mkdir(exist_ok=True)
    a = plan()
    dump(O / "earlyplan.json", a)
    with Pool(2) as pool:
        list(pool.map(work, list(prepare(a))[::-1]))
