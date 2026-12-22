"""Repeat rejected searches with a processing stage and minimal fields."""

from west import *


def run(s):
    ra0, ra1, y0, y1, instr, stage = s
    q = dict(
        outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proposal proc_type prod_type OBJECT caldat release_date seeing".split(),
        search=[
            ["caldat", str(y0) + "-01-01", str(y1) + "-12-31"],
            ["instrument", instr],
            ["ra_center", ra0, ra1],
            ["dec_center", -10, 11],
            ["proc_type", stage],
            ["obs_type", "object"],
        ],
    )
    if stage == "instcal":
        q["search"].append(["prod_type", "image"])
    try:
        f = fetch(
            "meridian/" + "_".join(map(str, s)) + ".json",
            "https://astroarchive.noirlab.edu/api/adv_search/find/",
            params={"limit": 0},
            post=q,
            attempts=2,
            timeout=100,
        )
        print(s, len(load(f)) - 1, flush=True)
        return [dict(r, instrument=instr) for r in load(f)[1:]]
    except Exception as e:
        print(s, str(e)[:110], flush=True)
        return []


if __name__ == "__main__":
    jobs = [
        (350, 359.999999, y, y, "decam", stage)
        for stage in ["instcal", "raw"]
        for y in range(2012, 2016)
    ]
    for l, h in [(0, 19), (325, 359.999999)]:
        jobs += [
            (l, h, 2000, 2026, i, "instcal")
            for i in ["mosaic3", "mosaic_1_1", "mosaic_2", "mosaic_1", "90prime"]
        ]
    extra = []
    for a in Pool(3).map(run, jobs):
        extra.extend(a)
    inventory(
        extra + [r for f in sorted((W / "noir").glob("*.json")) for r in load(f)[1:]]
    )
