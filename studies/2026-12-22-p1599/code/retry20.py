from predict import *


def jobs():
    for d in [59139, 58995, 58996, 58997]:
        aux = {
            "center": load(O / "orbits.json")["2017_None_0.08"]["p"],
            "original": load(O / "orbits.json")["2019_None_0.08"]["p"],
        }
        for k, p in aux.items():
            v = track(Time([d + (0.45 if d == 59139 else 0.59)], format="mjd"))(p)[0]
            yield ("P" + str(d) + k, *v, 5, "R", False)


if __name__ == "__main__":
    system()
    for r in Pool(2).map(warp, jobs()):
        dump(O / "extra" / r["name"], r)
