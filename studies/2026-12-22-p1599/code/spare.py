from robust import *


def reserve():
    used = {
        q["dateobs_center"]
        for k in ("old", "recent", "validation", "late")
        for q in load(O / ("jobs_" + k + ".json"))
    }
    used.update(
        q["dateobs_center"]
        for q in load(O / "window_train.json")["rows"]
        if q["proposal"] == settings["exclude"]
    )
    t = np.arange(55900, 61443, 2.0)
    coords = predict([locked()], Time(t, format="mjd"), W84)[0]
    pos = CubicSpline(t, coords)
    records = {}
    for f in sorted((W / "other").glob("20??.json")):
        for r in sorted(load(f)[1:], key=lambda r: r["archive_filename"]):
            d = r["dateobs_center"]
            if (
                not d
                or d in used
                or r["proposal"] == settings["exclude"]
                or not r["exposure"]
                or r["exposure"] < 10
                or not r["ifilter"]
                or r["ifilter"][0] not in "grizY"
            ):
                continue
            mjd = (
                float(np.datetime64(d.rstrip("Z"), "ms").astype(int)) / 86400000 + 40587
            )
            if (
                np.linalg.norm(
                    (pos(mjd) - [r["ra_center"], r["dec_center"]]) * [0.994, 1]
                )
                > 1.13
            ):
                continue
            sky = track(Time([mjd], format="mjd"), W84)(locked())[0]
            records[d] = dict(r, mjd=mjd, sky=sky, sigma=[0, 0])
    return sorted(records.values(), key=lambda v: v["mjd"])


if __name__ == "__main__":
    r = reserve()
    print(
        len(r),
        Counter(
            (q["caldat"][:4], q["ifilter"][0], q["exposure"]) for q in r
        ).most_common(25),
    )
    dump(O / "spare_plan.json", r)
