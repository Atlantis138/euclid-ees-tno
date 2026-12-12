from eph import *
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import io

T = load()


def cad(job):
    year, inst = job
    f = Path(f"/tmp/{inst}{year}.csv")
    if f.exists():
        return
    d = int(Time(f"{year}-01-01").mjd)
    q = T(np.arange(d, d + 368, 6))[:, :72]
    a, b = q.min((0, 1)) - 0.9
    c, e = q.max((0, 1)) + 0.9
    if c - a > 60:
        return
    query = f"""select o.observationID,o.instrument_name,o.proposal_id,p.productID,p.time_bounds_lower,p.time_exposure,p.energy_bandpassName,p.position_bounds,p.calibrationLevel from caom2.Observation o join caom2.Plane p on o.obsID=p.obsID where o.collection='{("SUBARU" if inst == "HSC" else "CFHT")}' and o.instrument_name='{inst}' and p.calibrationLevel={1 if inst == "HSC" else 2} and p.time_bounds_lower between {d} and {d + 366} and INTERSECTS(POLYGON('ICRS',{a},{b},{c},{b},{c},{e},{a},{e}),p.position_bounds)=1"""
    for j in range(3):
        try:
            r = requests.get(
                "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
                params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query),
                timeout=65,
            )
            print(year, inst, r.status_code, len(r.content), r.text[:60], flush=True)
            if r.ok and "observationID" in r.text:
                f.write_bytes(r.content)
                return
        except Exception as ex:
            print(type(ex))


if __name__ == "__main__":
    out = []
    for f in sorted(Path("/tmp").glob("noir20??")):
        for r in json.load(open(f))[1:]:
            if r["exposure"] < 30:
                continue
            t = (
                float(np.datetime64(r["dateobs_center"].rstrip("Z"), "ms").astype(int))
                / 86400000
                + 40587
            )
            q = T(t)[:72]
            sep = np.linalg.norm(q - [r["ra_center"], r["dec_center"]], axis=1)
            if sep.min() < 1.16:
                out.append(
                    {k: v for k, v in r.items() if ":" not in k}
                    | dict(mjd=t, sep=sep.min(), center=sep[36])
                )
    print(
        len(out),
        Counter(r["caldat"] for r in out if r["center"] < 1.1).most_common(30),
        flush=True,
    )
    json.dump(out, open("results/noir.json", "w"))
    list(
        ThreadPoolExecutor(5).map(
            cad,
            [
                (y, i)
                for y in range(2026, 2002, -1)
                for i in ["HSC", "MegaPrime"]
                if y >= 2013 or i != "HSC"
            ],
        )
    )
