"""Lock earlier W84 central coverage before imaging. Later dates remain separate."""

from noirplan import *

if __name__ == "__main__":
    ids = {}
    for f in sorted((cache / "decam").glob("*.json")):
        h = load(f)[0]
        if "EXPNUM" in h:
            ids[h["EXPNUM"]] = f.stem
    jobs = [r for r in select() if r["dateobs_center"] < "2014-02"]

    def ready(r):
        k = "decam/" + r["md5sum"] + ".json"
        log = W / "log" / hashlib.sha256(k.encode()).hexdigest()
        if (W / k).exists():
            return one(r)
        if log.exists() and len(load(log)["errors"]) >= 4:
            return dict(r, error=load(log)["errors"][-1][1])
        raise ValueError("Header not finished: " + r["dateobs_center"])

    system()
    out = []
    for r in Pool(3).map(ready, jobs):
        if "expnum" in r:
            r["old"] = ids.get(r["expnum"])
            ids[r["expnum"]] = r["md5sum"]
        out.append(r)
    q = [r for r in out if r.get("chips") and not r.get("old")]
    print(len(out), len(q), [(r["expnum"], r["exposure"]) for r in q])
    save("cohort", dict(rows=out, jobs=q))
