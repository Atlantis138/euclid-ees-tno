"""Static Legacy Surveys cutouts and calibration fields for DECam."""

from width import *
import warnings

warnings.filterwarnings("ignore")


def sample_rows(ctrl):
    if ctrl:
        return [
            dict(r, group=i % 2)
            for i, r in enumerate(read("aux_jobs")["control"])
            if r.get("files")
        ]
    return inputs_decam()


def reference(job):
    j, r, geo, ctrl = job
    c = geo["position"]
    delta = np.linalg.norm(geo["tangent"])
    size = min(2048, int(np.ceil((2.3 * delta + 93) / 0.262 / 16)) * 32)
    band = r["ifilter"][0]
    errors = []
    # A common template per band suffices for the short control run.
    if ctrl:
        c = [12.71, 5.5085]
        size = 820
    for b in dict.fromkeys([band, "r"]):
        key = "templates/" + ("SE106" if ctrl else r["md5sum"]) + "_" + b + ".fits"
        try:
            f = query(
                key,
                "https://www.legacysurvey.org/viewer/fits-cutout",
                params=dict(
                    ra="%.7f" % c[0],
                    dec="%.7f" % c[1],
                    layer="ls-dr10",
                    pixscale=0.262,
                    bands=b,
                    size=size,
                ),
                timeout=70,
                attempts=3,
            )
            with fits.open(f) as hd:
                a = hd[0].data.squeeze()
                if a.shape != (size, size) or not np.nanstd(a) > 0:
                    raise ValueError("no image coverage")
            return dict(id=r["md5sum"], key=key, size=size, band=b, errors=errors)
        except Exception as e:
            errors.append(str(e)[:100])
    return dict(id=r["md5sum"], errors=errors)


def catalogue(ctrl):
    k = "control" if ctrl else "target"
    ra, de, r = (12.71, 5.508, 0.48) if ctrl else (13.7, 6.8, 1.28)
    sql = f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{r})) AND ruwe < 1.4 AND phot_g_mean_mag BETWEEN 16 AND 20 AND pmra IS NOT NULL AND bp_rp BETWEEN 0.5 AND 1.6"
    f = query(
        "gaia/weights_" + k + ".csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=sql),
        timeout=90,
    )
    return np.loadtxt(f, delimiter=",", skiprows=1)


def fetch_all(ctrl):
    tag = "control" if ctrl else "target"
    rows = sample_rows(ctrl)
    geo = (
        [dict(position=r["sky"], tangent=[2, 0]) for r in rows]
        if ctrl
        else load(R / "width.json")["geometry"]
    )
    try:
        print("stars", len(catalogue(ctrl)), flush=True)
    except Exception as e:
        print(str(e)[:90])
    result = []
    for row in Pool(1 if ctrl else 4).map(
        reference, [(i, r, g, ctrl) for i, (r, g) in enumerate(zip(rows, geo))]
    ):
        result.append(row)
        print(len(result), row.get("key", row), flush=True)
        save("templates_" + tag, result)


if __name__ == "__main__":
    fetch_all(True)
    fetch_all(False)
