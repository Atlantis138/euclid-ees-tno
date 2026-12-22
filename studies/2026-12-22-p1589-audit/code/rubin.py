"""Check X05 observing opportunities in Rubin visit metadata only."""

from common import *
from fit import *
import sqlite3
from matplotlib.path import Path as Polygon

oldrub = prior.parent / "2026-12-11-p1574-rubin-check/results"


def check(src):
    key = src["url"].split("/")[-1]
    try:
        f = query("rubin/" + key, src["url"], timeout=200, attempts=3)
        assert (
            hashlib.file_digest(f.open("rb"), "sha256").hexdigest() == src["sha256"]
        ), "database changed"
        db = sqlite3.connect(f.as_uri() + "?mode=ro&immutable=1", uri=True)
        rows = db.execute(
            "select observationId,day_obs,band,fieldRA,fieldDec,exp_midpt_mjd,visitExposureTime,fiveSigmaDepth,s_region,img_type from observations where fieldRA between 9 and 21 and fieldDec between 2 and 11 and exp_midpt_mjd is not null"
        ).fetchall()

        def inside(txt, sky):
            toks = txt.upper().replace("POLYGON", " ").replace("ICRS", " ").split()
            poly = np.array([float(x) for x in toks]).reshape(-1, 2)
            return Polygon(np.vstack([poly, poly[:1]])).contains_points(sky)

        prev = load(oldrub / "coverage.json")[key]["visits"]
        for r in prev:
            region = db.execute(
                "select s_region from observations where observationId=?", (r["id"],)
            ).fetchone()[0]
            assert inside(region, [r["pred"]])[0]
        out = dict(
            db=key,
            field_checks=len(prev),
            region_visits=len(rows),
            hits=[],
            absent_polygons=0,
        )
        if rows:
            dates = Time([r[5] for r in rows], format="mjd", scale="tai")
            states = [r for r in read("profile") if r["el"][0] > 0]
            grid = np.array([r["s"] for r in states])
            xy = predict([r["p"] for r in states], dates, site("X05")).transpose(
                1, 0, 2
            )
            sep = np.linalg.norm(
                (xy - np.array([r[3:5] for r in rows])[:, None]) * [0.992, 1.0], axis=-1
            )
            out["min_separation"] = sep.min()
            for j in np.flatnonzero(sep.min(1) < 2.2):
                oid, day, band, ra, de, mjd, exp, depth, region, kind = rows[j]
                if not region:
                    out["absent_polygons"] += 1
                    continue
                keep = inside(region, xy[j])
                if keep.any():
                    out["hits"].append(
                        dict(
                            id=oid,
                            day=day,
                            band=band,
                            exposure=exp,
                            depth=depth,
                            kind=kind,
                            mjd=mjd,
                            min_s=min(grid[keep]),
                            max_s=max(grid[keep]),
                            nominal=bool(keep[43]),
                            sky=xy[j, 43],
                        )
                    )
        print(key, len(rows), len(out["hits"]), flush=True)
        return out
    except Exception as e:
        print(e, flush=True)
        return dict(db=key, error=str(e)[:140])


if __name__ == "__main__":
    rows = []
    for src in load(oldrub / "MANIFEST.json")["external_inputs"][:2]:
        rows.append(check(src))
        save("rubin", rows)
