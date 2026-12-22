from robust import *


def comparison(p):
    out = {}
    for tag in ["old", "late"]:
        files = load(O / ("jobs_" + tag + ".json"))
        a = np.array([sampleone(q, [p])[0] for q in files])
        ok = np.isfinite(a[:, 0])
        z = score(a[ok], [q for q, b in zip(files, ok) if b])
        print(tag, z, flush=True)
        out[tag] = dict(
            score=z, values=a[:, 0], dates=[q["dateobs_center"] for q in files]
        )
    return out


def hsc_at(p):
    out = {}
    for r in load(O / "earlyplan.json"):
        sky = track(Time([r["r"]["mjd"]], format="mjd"))(p)[0]
        r["pos"] = np.broadcast_to(sky, (87, 2))
        import earlytest

        z, _ = earlytest.frame(r)
        print(r["key"], sky, z[:, 0, 0], flush=True)
        out[r["key"]] = dict(sky=sky, z=z[:, 0, 0])
    a, w, info = read("NOV")
    cal(a, info)
    b, d = motion(w, info, p)
    v = sample(a, b + d)
    norm = np.array(load(O / "windowNOV.json")["norm"])
    z = empirical(v, groups(info), norm)
    print("NOV", b, z, v, flush=True)
    out["NOV"] = dict(xy=b, z=z, v=v)
    return out


if __name__ == "__main__":
    p = locked()
    dump(O / "other939.json", clean(dict(hsc=hsc_at(p), decam=comparison(p))))
