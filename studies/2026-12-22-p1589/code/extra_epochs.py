"""Small date-matched HSCLA cutout probes at nominal positions."""

from subextra import *

z = load(O / "fit_link.json")
jobs = []
for year in range(2014, 2021):
    for month, day in [(8, 26), (9, 23), (11, 1)]:
        if (year, month) in [(2017, 9), (2019, 11)]:
            continue
        date = f"{year}-{month:02d}-{day:02d}"
        t = Time([date + "T11:00"])
        ra, de = track(t)(z["p"])[0]
        for b in (["R", "I", "G"] if month == 9 else ["R"]):
            jobs.append((date + b, ra, de, 4, b, False))
out = []
for r in Pool(1).map(warp, jobs):
    out.append(r)
    dump(O / "extra_epochs.json", out)
