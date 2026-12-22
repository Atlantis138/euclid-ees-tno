from spare import *


def go():
    settings["weights"]["Y"] = 0.35
    r = load(O / "spare_plan.json")
    a = list(Pool(4).map(download, r))
    dump(O / "jobs_spare.json", a)
    arr = np.array([sampleone(q, [locked()])[0] for q in a])
    ok = np.isfinite(arr[:, 0])
    files = [q for q, m in zip(a, ok) if m]
    data = arr[ok]
    z = score(data, files) if len(files) >= 2 else {}
    halves = (
        [score(x, f) for x, f in zip(np.array_split(data, 2), np.array_split(files, 2))]
        if len(files) >= 4
        else []
    )
    dates = set(q["dateobs_center"][:10] for q in files)
    passed = (
        len(files) >= 8
        and len(dates) >= 3
        and z["z"] >= 5
        and z["tail"] < 0.01
        and z["positive"] > len(files) / 2
        and min(v["z"] for v in halves) >= 2
    )
    print(z, halves, len(dates), passed, flush=True)
    dump(
        O / "sparetest.json",
        clean(
            dict(
                n=len(files),
                dates=sorted(dates),
                scores=arr[:, 0],
                joint=z,
                halves=halves,
                passed=passed,
            )
        ),
    )


if __name__ == "__main__":
    go()
