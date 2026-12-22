"""Retry masks where NOIRLab put a matching filename in a different path."""

import quality as q
from quality import *

if __name__ == "__main__":
    q.names = {
        r["md5sum"]: r["archive_filename"]
        for k in ["old", "recent", "validation", "late"]
        for r in read("jobs_" + k)
    }
    q.names.update(
        {r["md5sum"]: r["archive_filename"] for r in load(R / "cohort.json")["jobs"]}
    )
    rows = {
        r["expnum"]: r
        for k in ["new", "prior"]
        for r in load(R / ("refs_" + k + ".json"))
    }
    q.lookup = {}
    dates = defaultdict(list)
    for f in sorted((W / "dq").glob("*.json")):
        for r in load(f)[1:]:
            q.lookup[Path(r["archive_filename"]).name] = r
            if r.get("dateobs_center"):
                dates[r["dateobs_center"][:19]].append(r)
    jobs = []
    for k in ["new", "prior"]:
        for r in load(R / ("dq_" + k + ".json")):
            if "error" not in r:
                continue
            row = rows[r["expnum"]]
            name = Path(q.names[row["id"]]).name.replace("_ooi_", "_ood_")
            if name.startswith("tu"):
                d = Time(row["mid"], format="mjd").isot[:19]
                possible = dates[d]
                if len(possible) == 1 and Path(
                    possible[0]["archive_filename"]
                ).name.startswith("tu"):
                    name = Path(possible[0]["archive_filename"]).name
            if name in q.lookup:
                q.names[row["id"]] = name
                jobs.append((k, row))
    out = list(Pool(3).map(request, jobs))
    print([(r["expnum"], r.get("error"), r.get("passes")) for r in out])
    save("rematch", out)
