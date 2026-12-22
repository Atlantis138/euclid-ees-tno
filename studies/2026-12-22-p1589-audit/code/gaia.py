"""Check absolute astrometry with Gaia DR3 proper motions and parallaxes."""

from common import *
from alternates import sources, scale, cKDTree, Time
from fit import topocenter, SUBARU, vector, tan, solve, track
import csv


def anchor(tag, ra, de):
    sql = f"""SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},0.32)) AND ruwe < 1.4 AND phot_g_mean_mag BETWEEN 14 AND 21 AND pmra IS NOT NULL"""
    f = query(
        "gaia/" + tag + ".csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
    )
    data = np.array(
        [[float(x) for x in row[1:]] for row in list(csv.reader(f.open()))[1:]]
    )
    print(tag, data.shape, flush=True)
    return data


def cal(r, stars):
    center = np.array(r["psf"]["radec"])
    sc = scale(center)
    ra, de = stars[:, 0], stars[:, 1]
    east = vector(ra + 90, 0 * ra)
    north = np.cross(vector(ra, de), east)
    t = Time(r["mjd"], format="mjd")
    eye = topocenter(t, SUBARU)
    shift = (
        stars[:, 2:4] * (t.tcb.jyear - 2016.0)
        - stars[:, 4, None] * np.c_[east @ eye, north @ eye]
    )
    pos = (stars[:, :2] - center) * sc + shift * 0.001
    tree = cKDTree(pos)
    rows = []
    for f in r["frames"]:
        xy = (sources(f) - center) * sc
        dist, index = tree.query(xy)
        sel = dist < 0.35
        if sum(sel) < 5:
            rows.append(dict(frame=f["id"], n=int(sum(sel)), rejected=True))
            continue
        d = pos[index[sel]] - xy[sel]
        m = np.median(d, axis=0)
        close = np.linalg.norm(xy[sel], axis=1) < 180
        rows.append(
            dict(
                frame=f["id"],
                n=len(d),
                en=m,
                scatter=1.4826 * np.median(abs(d - m), axis=0),
                local=np.median(d[close], axis=0) if sum(close) >= 3 else None,
            )
        )
    use = np.array([a["en"] for a in rows if "en" in a])
    loc = np.array([a["local"] for a in rows if a.get("local") is not None])
    if not len(use):
        return dict(frames=rows, failed=True)
    med = np.median(use, axis=0)
    out = dict(
        frames=rows,
        n=len(use),
        offset=med,
        rms=use.std(0),
        corrected=center + med / sc,
        unshifted=center,
        local=np.median(loc, axis=0) if len(loc) else None,
        n_local=len(loc),
    )
    print(r["mjd"], len(use), med, out["local"], flush=True)
    return out


if __name__ == "__main__":
    stages = [
        ("control", read("control_vet"), 10.14, 6.416),
        ("target", read("hold") + read("training"), 10.655, 6.22),
    ]
    out = {}
    for tag, rows, ra, de in stages:
        stars = anchor(tag, ra, de)
        ls = [cal(r, stars) for r in rows]
        out[tag] = ls
        save("gaia", out)
        if tag == "target" and all("corrected" in r for r in ls):
            fits = {}
            for sig in [0.04, 0.08, 0.16]:
                g = [
                    (
                        track(Time([r["mjd"]], format="mjd")),
                        np.array([row["corrected"]]),
                        sig,
                    )
                    for r, row in zip(rows, ls)
                ]
                fits[str(sig)] = solve(read("fit_link")["p"], g)
            out["fits"] = fits
            save("gaia", out)
