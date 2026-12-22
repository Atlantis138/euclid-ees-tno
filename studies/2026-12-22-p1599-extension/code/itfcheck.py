"""Frozen range track, all optical ground records. Compare precise and approximate ephemerides."""

from shared import *
from itf import parse
import gzip


def run():
    fetch("ObsCodes.html", "https://www.minorplanetcenter.net/iau/lists/ObsCodes.html")
    times = np.arange(49700, 61425, 2.0)
    sky = predict([p0], Time(times, format="mjd"))[0]
    sky[:, 0] = (sky[:, 0] + 180) % 360 - 180
    days = np.arange(49710, 61410)
    c = CubicSpline(times, sky)(days + 0.5)
    bins = []
    counts = Counter()
    with gzip.open(cache / "itf.txt.gz", "rt", errors="ignore") as f:
        for line in f:
            counts["total"] += 1
            if line[14] in "sSrvV" or line[77:80] == "273":
                counts["aux_or_space"] += 1
                continue
            try:
                d, x, y = parse(line)
            except (ValueError, KeyError, IndexError):
                counts["parse_or_year"] += 1
                continue
            day = int(d) - 49710
            if not 0 <= day < len(days):
                counts["other_time"] += 1
                continue
            counts["parsed"] += 1
            if abs(c[day, 0] - x) > 0.12 or abs(c[day, 1] - y) > 0.12:
                continue
            bins.append((d, x, y, line.rstrip()))
    out = []
    for d, x, y, l in bins:
        try:
            loc = site(l[77:80])
        except Exception:
            counts["missing_site"] += 1
            continue
        sky = coords(d, loc, ps=[p0])[0]
        diff = residual(sky, np.array([[x, y]]))[0]
        out.append(dict(mjd=d, record=l, en=diff, miss=np.linalg.norm(diff)))
    out.sort(key=lambda v: v["miss"])
    inside = [r for r in out if r["miss"] < 60]
    print(counts, len(bins), len(inside), out[:2])
    save(
        "itfcheck",
        dict(
            counts=counts,
            box=len(bins),
            within60=len(inside),
            nearest=out[: max(10, len(inside))],
        ),
    )


if __name__ == "__main__":
    run()
