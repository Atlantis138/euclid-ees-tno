"""Header sweep across each year's opposition loops, then at dates named in the headers."""

from shared import *
import re


def probe(job):
    mjd, b, ss, mode = job
    x, y = coords(mjd)[0, 0]
    key = mode + str(int(mjd)) + b + ("SSP" if ss else "LA")
    path = W / "probe" / key
    if not path.exists():
        r = warp((key, x, y, 2, b, ss))
        dump(path, r)
    return load(path)


def hits():
    oldrows = list((old / "results/extra").glob("*"))
    obs = {}
    for f in oldrows + list((W / "probe").glob("*")):
        z = load(f)
        for r in z.get("rows", []):
            t = r["mjd"]
            if t < 56500 or t > 59300:
                continue
            b, ss = z["job"][-2:]
            d = int(t)
            visit = int(re.search(r"(\d+)\.fits", r["id"])[1])
            k = visit, b, ss
            ismatched = f.name.startswith("X") and f.name[1:6] == str(d)
            if k not in obs or ismatched:
                obs[k] = dict(
                    visit=visit,
                    mjd=t,
                    exp=r["exp"],
                    band=b,
                    ssp=ss,
                    match=ismatched,
                    source=f.name,
                )
    return list(obs.values())


def targeted():
    obs = hits()
    pairs = sorted(
        {
            (int(r["mjd"]), r["band"], r["ssp"])
            for r in obs
            if int(r["mjd"]) not in [58758, 58788]
            or r["band"] != ("R" if int(r["mjd"]) == 58758 else "G")
        }
    )
    print(len(pairs), "day jobs", flush=True)
    with Pool(3) as pool:
        list(pool.map(probe, [(d + 0.39, b, ss, "X") for d, b, ss in pairs]))
    obs = hits()
    save("hsc_inventory", obs)
    print(
        "exact",
        Counter((int(r["mjd"]), r["band"], r["ssp"]) for r in obs if r["match"]),
        flush=True,
    )


if __name__ == "__main__":
    system()
    (W / "probe").mkdir(exist_ok=True)
    if "extra" in cmd:
        q = approx(56400, 59500)
        jobs = []
        samples = []
        for y in range(2013, 2021):
            for m in [10, 7, 12, 8, 9, 6, 11, 1, 2, 5, 3, 4]:
                d = Time(f"{y}-{m:02}-14T09:10:00").mjd
                if samples and np.linalg.norm(q(d) - samples, axis=1).min() < 0.40:
                    continue
                samples.append(q(d))
                for b in "RIZGY":
                    for ss in [True, False]:
                        if ss and d > 58850:
                            continue
                        jobs.append((d, b, ss, "M"))
        print(len(jobs), flush=True)
        with Pool(3) as pool:
            list(pool.map(probe, jobs))
    targeted()
