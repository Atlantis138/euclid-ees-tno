from scan import *


def assess(q):
    day = int(q["name"][1:6])
    r = []
    if not q.get("rows"):
        return dict(error=q.get("error", "no product"))
    path = W / ("warp/" + q["name"] + ".tar")
    rows = {a["id"]: a for a in q["rows"]}
    with tarfile.open(path) as tar:
        for m in tar:
            t = rows[m.name]["mjd"]
            if int(t) != day:
                continue
            with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                ok = (
                    np.isfinite(h[1].data)
                    & np.isfinite(h[3].data)
                    & (h[3].data > 0)
                    & (h[2].data & 6047 == 0)
                )
                r.append(dict(mjd=t, id=m.name, fraction=ok.mean()))
    print(q["name"], len(r), sum(v["fraction"] > 0 for v in r))
    return dict(visits=r)


if __name__ == "__main__":
    dump(
        O / "coverage20.json",
        {q.name: assess(load(q)) for q in sorted((O / "extra").glob("P*"))},
    )
