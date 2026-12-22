"""Survey-level footprint triage, adapting P1-583 cover.py. Inputs contain no target pixels."""

from family import *
from matplotlib.path import Path as Poly
from collections import Counter


def query(job):
    year, inst = job
    try:
        if inst == "DECam":
            q = dict(
                outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proposal proc_type prod_type OBJECT caldat release_date seeing".split(),
                search=[
                    ["caldat", f"{year}-01-01", f"{year}-12-31"],
                    ["instrument", "decam"],
                    ["ra_center", 0, 23],
                    ["dec_center", -4, 14],
                    ["prod_type", "image"],
                    ["proc_type", "instcal"],
                    ["obs_type", "object"],
                ],
            )
            f = fetch(
                f"other/{year}.json",
                "https://astroarchive.noirlab.edu/api/adv_search/find/",
                params={"limit": 0},
                post=q,
            )
        else:
            d = int(Time(f"{year}-01-01").mjd)
            q = T(np.arange(d, d + 368, 6))
            a, b = q.min((0, 1)) - 0.5
            c, e = q.max((0, 1)) + 0.5
            query = f"""select o.observationID,o.instrument_name,o.proposal_id,p.productID,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,p.position_bounds,p.calibrationLevel from caom2.Observation o join caom2.Plane p on o.obsID=p.obsID where o.collection='{('SUBARU' if inst=='HSC' else 'CFHT')}' and o.instrument_name='{inst}' and p.calibrationLevel={1 if inst=='HSC' else 2} and p.time_bounds_lower between {d} and {d+366} and INTERSECTS(POLYGON('ICRS',{a},{b},{c},{b},{c},{e},{a},{e}),p.position_bounds)=1"""
            f = fetch(
                f"other/{inst}{year}.csv",
                "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
            )
        print(f.name, f.stat().st_size, flush=True)
    except Exception as e:
        print(job, str(e)[:80])


def lookup(T, tag):
    out = []
    failed = []
    for f in sorted((W / "other").glob("*")):
        try:
            if f.suffix == ".json":
                rows = load(f)[1:]
                for r in rows:
                    if r["exposure"] < 30:
                        continue
                    t = (
                        float(
                            np.datetime64(r["dateobs_center"].rstrip("Z"), "ms").astype(
                                int
                            )
                        )
                        / 86400000
                        + 40587
                    )
                    q = T(t)
                    sep = np.linalg.norm(
                        (q - [r["ra_center"], r["dec_center"]]) * [0.994, 1], axis=1
                    )
                    if sep.min() < 1.16:
                        out.append(
                            {k: v for k, v in r.items() if ":" not in k}
                            | dict(mjd=t, sep=sep.min(), nom=sep[0])
                        )
            else:
                assert "observationID" in f.read_text()[:200]
                for r in csv.DictReader(f.open()):
                    if not r["position_bounds"].startswith("POLYGON"):
                        continue
                    t = float(r["time_bounds_lower"])
                    q = T(t)
                    pts = np.fromstring(r["position_bounds"][8:], sep=" ").reshape(
                        -1, 2
                    )
                    pts[:, 0] = (pts[:, 0] - q[0, 0] + 180) % 360 - 180 + q[0, 0]
                    hit = Poly(pts).contains_points(q)
                    if hit.any():
                        out.append(
                            dict(r, mjd=t, nom=0 if hit[0] else 2, count=hit.sum())
                        )
        except Exception as e:
            failed.append([f.name, str(e)])
    print("failed", failed)
    print(
        len(out),
        Counter(
            (r.get("caldat", r.get("instrument_name")), r.get("ifilter", " ")[0])
            for r in out
            if r["nom"] < 1.1
        ).most_common(40),
    )
    dump(O / (tag + ".json"), dict(failed=failed, rows=out))


def path(ps):
    days = np.arange(52635, 61420, 4)
    q = predict(ps, Time(days, format="mjd")).transpose(1, 0, 2)
    q[:, :, 0] = (q[:, :, 0] + 180) % 360 - 180
    return CubicSpline(days, q)


if __name__ == "__main__":
    grid = load(O / "family.json")["grid"]
    ps = [profile(None, sd=0.2)["p"]] + [
        r["p"] for r in grid if r["p"][4] in [46, 50.65, 54] and r["p"][5] % 1 == 0
    ]
    T = path(ps)
    list(
        Pool(3).map(
            query,
            [
                (y, i)
                for y in range(2026, 2002, -1)
                for i in ["DECam", "MegaPrime", "HSC"]
                if y >= 2012 or i == "MegaPrime"
            ],
        )
    )
    lookup(T, "footprints")
