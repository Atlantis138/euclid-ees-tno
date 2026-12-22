from family import *
from chip import find_ccd, HOST
from astropy.io import fits
from astropy.wcs import WCS
import warnings

warnings.filterwarnings("ignore")
settings = load(root / "config/extend.json")


def select(which):
    rows = load(O / "window_train.json")["rows"]
    sel = {}
    for r in sorted(rows, key=lambda r: r["archive_filename"]):
        if (
            r["nom"] > 1.1
            or r["exposure"] < 35
            or r["ifilter"][0] not in "griz"
            or r["proposal"] == settings["exclude"]
        ):
            continue
        d = r["caldat"]
        kind = (
            "recent"
            if "2022" <= d < "2024-02"
            else (
                "validation"
                if "2024-02" <= d < "2025-02"
                else (
                    "old"
                    if "2013" <= d < "2019"
                    else "late" if "2025-06" <= d < "2025-07" else "skip"
                )
            )
        )
        if which == kind:
            sel[r["dateobs_center"]] = r
    return sorted(sel.values(), key=lambda r: r["mjd"])


def download(r):
    key = r["md5sum"]
    try:
        h = load(
            fetch(
                "decam/" + key + ".json",
                HOST + "/api/header/" + key + "/",
                params={"format": "json"},
            )
        )
        ra, de = r["sky"]
        pad = min(195, 4 * r["sigma"][1] + 25)
        chips = find_ccd(
            h,
            dict(
                ra_deg=ra,
                dec_deg=de,
                operational_major_arcsec=0,
                alternate_radec_deg={"a": [ra, de]},
            ),
            pad,
        )
        result = dict(r, chips=chips, files=[])
        for chip in chips:
            if chip["edge_distance_arcsec"] > pad:
                continue
            fn = f"decam/{key}-{chip['hdu']}.fits"
            f = fetch(
                fn,
                HOST + "/api/retrieve/" + key + "/",
                params={"hdus": "0," + str(chip["hdu"])},
                timeout=120,
            )
            with fits.open(f) as hd:
                assert len(hd) > 1
            result["files"].append(fn)
        print(key, len(chips), flush=True)
        return result
    except Exception as e:
        print(key, repr(e)[:120], flush=True)
        return dict(r, error=str(e)[:120])


if __name__ == "__main__":
    jobs = select(cmd[0])
    print(len(jobs), flush=True)
    out = []
    for r in Pool(6 if cmd[0] == "validation" else 4).map(download, jobs):
        out.append(r)
        dump(O / ("jobs_" + cmd[0] + ".json"), out)
