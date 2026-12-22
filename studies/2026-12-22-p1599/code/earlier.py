"""Metadata-only plan for archival single-visit tests."""

from predict import *


def candidates():
    for path in sorted((O / "extra").glob("D*")):
        v = load(path)
        day = int(v["name"][1:6])
        if day >= 58758:
            continue
        for r in v.get("rows", []):
            if int(r["mjd"]) == day:
                yield v, r


def plan():
    out = []
    ps = np.array([z["p"] for z in load(O / "profile.json")])
    for v, r in candidates():
        fn = track(Time([r["mjd"]], format="mjd"))
        pos = np.array([fn(p)[0] for p in ps])
        offset = residual(pos, np.broadcast_to(pos[43], pos.shape))
        key = v["name"] + "_" + r["id"][-11:-5]
        out.append(
            dict(
                key=key, r=r, pos=pos, offset=offset, band=v["job"][4], ssp=v["job"][5]
            )
        )
        print(key, r["exp"], np.round(offset[[0, -1]].ravel(), 2), flush=True)
    return out


if __name__ == "__main__":
    dump(O / "earlyplan.json", plan())
