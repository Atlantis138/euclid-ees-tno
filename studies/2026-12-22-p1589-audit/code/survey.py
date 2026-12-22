"""Time-dependent metadata sweep of the DECam, Mosaic and PS1 archives."""

from common import *
from fit import *
from collections import Counter


def paths(start=52500, stop=61430):
    dates = np.arange(start, stop, 3)
    samp = read("profile")
    ps = [r["p"] for r in samp if r["el"][0] > 0]
    pred = predict(ps, Time(dates, format="mjd")).transpose(1, 0, 2)
    pred[:, :, 0] = (pred[:, :, 0] + 180) % 360 - 180
    return CubicSpline(dates, pred)


def archive(pair):
    y, instr = pair
    try:
        q = dict(
            outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proposal proc_type prod_type OBJECT caldat release_date seeing".split(),
            search=[
                ["caldat", f"{y}-01-01", f"{y}-12-31"],
                ["instrument", instr],
                ["ra_center", 0, 23],
                ["dec_center", -1, 12],
                ["proc_type", "raw" if instr == "decam" else "instcal"],
                ["obs_type", "object"],
            ],
        )
        key = f"{instr}{y}"
        f = query(
            "noir/" + key + ".json",
            "https://astroarchive.noirlab.edu/api/adv_search/find/",
            params={"limit": 0},
            post=q,
            timeout=60,
        )
        print(key, len(load(f)) - 1, flush=True)
        return load(f)[1:]
    except Exception as e:
        print(y, instr, str(e)[:80], flush=True)
        return []


def diff(x):
    return (x + 180) % 360 - 180


def filter_rows(rows, T, radius):
    out = {}
    for r in sorted(rows, key=lambda r: r.get("archive_filename", "")):
        try:
            if not r.get("exposure") or r["exposure"] < 30:
                continue
            d = r["dateobs_center"]
            t = float(np.datetime64(d.rstrip("Z"), "ms").astype(int)) / 86400000 + 40587
            target = T(t)
            delta = target - [r["ra_center"], r["dec_center"]]
            delta[:, 0] = diff(delta[:, 0]) * 0.994
            sep = np.linalg.norm(delta, axis=1)
            if sep.min() < radius:
                out[d] = {k: v for k, v in r.items() if ":" not in k} | dict(
                    mjd=t,
                    minimum=sep.min(),
                    nom=sep[43],
                    sky=target[43],
                    sigma=[
                        0,
                        float(np.linalg.norm(target[44] - target[42]) * 3600 / 0.16),
                    ],
                )
        except (TypeError, ValueError, KeyError):
            continue
    return out


def decam():
    T = paths()
    oldids = {
        r["dateobs_center"]
        for f in ["recent", "validation", "old", "late"]
        for r in read("jobs_" + f)
    }
    oldids.update(
        r["dateobs_center"]
        for r in read("window_train")["rows"]
        if r["proposal"] == "2022B-926258"
    )
    allrows = filter_rows(
        [j for f in sorted((W / "other").glob("*.json")) for j in load(f)[1:]], T, 1.25
    )
    new = [r for k, r in allrows.items() if k not in oldids]
    print(
        "new reduction ids", len(new), Counter(r["caldat"][:4] for r in new), flush=True
    )
    save("unexamined", new)
    pool = Pool(4)
    raw = filter_rows(
        [
            r
            for ls in pool.map(archive, [(y, "decam") for y in range(2019, 2027)])
            for r in ls
        ],
        T,
        1.25,
    )
    mos = filter_rows(
        [
            r
            for ls in pool.map(archive, [(y, "mosaic3") for y in range(2015, 2020)])
            for r in ls
        ],
        T,
        0.56,
    )
    new_raw = [
        r
        for r in raw.values()
        if not any(abs(s["mjd"] - r["mjd"]) < 30 / 86400 for s in allrows.values())
    ]
    save(
        "other", dict(raw_count=len(raw), unmatched=new_raw, mosaic=list(mos.values()))
    )
    print("extra", len(raw), len(new_raw), len(mos), flush=True)


def files(q):
    x, y = q
    fkey = f"ps1/{x%360:.6f}_{y:.6f}"
    try:
        f = query(
            fkey,
            "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
            params=dict(
                ra=f"{x%360:.6f}", dec=f"{y:.6f}", filters="grizy", type="warp"
            ),
            timeout=30,
            attempts=3,
        )
        rows = [s.split() for s in f.read_text().splitlines()[1:]]
        return [
            dict(mjd=float(s[5]), band=s[4], file=s[7], bad=int(s[9]), query=[x, y])
            for s in rows
            if len(s) >= 10
        ]
    except Exception as e:
        print(fkey, str(e)[:80], flush=True)
        return []


def ps(second=False):
    if second:
        from peak import peak

        days = np.arange(55000, 57600, 3)
        z = predict([peak()], Time(days, format="mjd"))[0]
        z[:, 0] = (z[:, 0] + 180) % 360 - 180
        T = CubicSpline(days, np.repeat(z[:, None], 44, axis=1))
    else:
        T = paths(55000, 57600)
    days = np.arange(55100, 57500, 2)
    coords = T(days)[:, 43]
    jobs = []
    for t, c in zip(days, coords):
        if not 6 <= int(Time(t, format="mjd").iso[5:7]) <= 12:
            continue
        if len(jobs) and np.linalg.norm(c - jobs, axis=1).min() < 0.13:
            continue
        jobs.append(c)
    print("PS1", len(jobs), flush=True)
    out = {}
    cells = {}
    count = 0
    with Pool(4) as pool:
        for ls in pool.map(files, jobs):
            count += 1
            for r in ls:
                if r["bad"] or not 55100 <= r["mjd"] <= 57500:
                    continue
                p = T(r["mjd"])[43]
                dist = np.linalg.norm(np.array(r["query"]) - p)
                if dist > 0.29:
                    continue
                key = r["file"]
                if key not in out or out[key]["dist"] > dist:
                    out[key] = dict(r, sky=p, dist=dist)
            if not count % 15:
                print(count, len(out), flush=True)
    probes = {}
    for r in out.values():
        probes.setdefault(tuple(np.round(r["sky"], 3)), r["sky"])
    print("exact probes", len(probes), flush=True)
    matched = {}
    for ls in Pool(4).map(files, probes.values()):
        for r in ls:
            if r["bad"]:
                continue
            p = T(r["mjd"])[43]
            if np.linalg.norm(np.array(r["query"]) - p) < 0.002:
                matched[r["file"]] = dict(r, sky=p)
    final = sorted(matched.values(), key=lambda r: r["mjd"])
    print("final", len(final), Counter(r["band"] for r in final), flush=True)
    save(
        "panstarrs_peak" if second else "panstarrs",
        dict(initial=len(jobs), unique=len(probes), rows=final),
    )


if __name__ == "__main__":
    if "ps" in cmd:
        ps("peak" in cmd)
    else:
        decam()
