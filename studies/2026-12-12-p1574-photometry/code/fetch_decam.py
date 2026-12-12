"""Reference epochs on the same instrument: DECam 2023-12-31 (pilot programme) and DECam 2024 (Oct-Dec).

Query NOIRLab for instcal images + DQ masks, predict P1-574 with the same no-DES orbit ("nodes",
$WORK/phot/nodes_state.json written by positions.py), download only the CCD holding the prediction, and
write targets in the format of results/positions_des.json for forced.py.

usage: python3 fetch_decam.py --work $WORK/phot --kernel de440s.bsp --pixels $WORK/decam_ref --out results/positions_ref.json
"""
import argparse, json, sys, time
from pathlib import Path

import numpy as np
import requests
from astropy.time import Time
from astropy.wcs import WCS

HOST = "https://astroarchive.noirlab.edu"
REPO = Path(__file__).resolve().parents[3]
EPOCHS = {
    "2023": dict(caldat=["2023-12-30", "2023-12-31"], ra=[12.2, 13.3], dec=[5.3, 6.5]),
    "2024": dict(caldat=["2024-10-01", "2025-01-15"], ra=[13.0, 15.8], dec=[5.8, 7.5]),
}
FIELDS = ["archive_filename", "md5sum", "dateobs_center", "caldat", "ra_center", "dec_center", "proposal",
          "exposure", "ifilter", "prod_type", "proc_type"]


def query(e):
    q = dict(outfields=FIELDS, search=[["caldat", *e["caldat"]], ["instrument", "decam"], ["proc_type", "instcal"],
                                       ["ra_center", *e["ra"]], ["dec_center", *e["dec"]], ["exposure", 30, 400]])
    for k in range(5):
        try:
            r = requests.post(f"{HOST}/api/adv_search/find/", params={"limit": 0}, json=q, timeout=(15, 120))
            r.raise_for_status()
            return q, r.json()[1:]
        except requests.RequestException as ex:
            print("retry", k, ex, flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError("query failed")


def header(md5, d):
    p = d / "headers" / f"{md5}.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    if not p.exists():
        for k in range(5):
            try:
                r = requests.get(f"{HOST}/api/header/{md5}/", params={"format": "json"}, timeout=(15, 120))
                r.raise_for_status()
                p.write_text(r.text)
                break
            except requests.RequestException as ex:
                print("retry", k, ex, flush=True)
                time.sleep(5 * (k + 1))
    return json.loads(p.read_text())


def retrieve(md5, hdu, path):
    if path.exists():
        return
    for k in range(5):
        try:
            r = requests.get(f"{HOST}/api/retrieve/{md5}/", params={"hdus": f"0,{hdu}"}, timeout=(15, 600))
            r.raise_for_status()
            path.with_suffix(".tmp").write_bytes(r.content)
            path.with_suffix(".tmp").rename(path)
            return
        except requests.RequestException as ex:
            print("retry", k, ex, flush=True)
            time.sleep(5 * (k + 1))
    raise RuntimeError(f"retrieve failed {md5}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--kernel", type=Path, required=True)
    p.add_argument("--pixels", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    a.pixels.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(a.work / "subaru/validation/code"))
    import frozen
    state = json.loads((a.work / "nodes_state.json").read_text())
    log, targets = [], []
    for ep, e in EPOCHS.items():
        q, rows = query(e)
        log.append(dict(epoch=ep, query=q, n_rows=len(rows)))
        img = [r for r in rows if r["prod_type"] == "image" and r["ifilter"][:1] in "gri"]
        dqs = {(r["dateobs_center"], r["archive_filename"].rsplit("_", 1)[-1].split(".")[0]): r
               for r in rows if r["prod_type"] == "dqmask"}
        # one image per exposure, prefer a version with a matching DQ mask
        by = {}
        for r in img:
            v = r["archive_filename"].rsplit("_", 1)[-1].split(".")[0]
            dq = dqs.get((r["dateobs_center"], v))
            if r["dateobs_center"] not in by or (by[r["dateobs_center"]][1] is None and dq is not None):
                by[r["dateobs_center"]] = (r, dq)
        exps = sorted(by.values(), key=lambda z: z[0]["dateobs_center"])
        if not exps:
            continue
        times = Time([r["dateobs_center"] for r, _ in exps], scale="utc")
        pos, cov, _ = frozen.project(state, a.kernel, times, "decam", alternatives=False)
        cand = [(r, dq, xy, c) for (r, dq), xy, c in zip(exps, pos, cov)
                if np.hypot((xy[0] - r["ra_center"]) * np.cos(np.radians(xy[1])), xy[1] - r["dec_center"]) <= 1.15]

        def one(job):
            r, dq, xy, c = job
            H = header(r["md5sum"], a.pixels)
            hit = None
            for i, h in enumerate(H[1:], 1):
                if not all(k in h for k in ("CTYPE1", "NAXIS1", "NAXIS2")):
                    continue
                x, y = WCS(h).celestial.world_to_pixel_values(xy[0], xy[1])
                if 0 <= x < h["NAXIS1"] and 0 <= y < h["NAXIS2"]:
                    hit = (i, h["EXTNAME"], float(x), float(y))
            key = Path(r["archive_filename"]).name.split("_oo")[0]
            rec = dict(exposure=key, file=Path(r["archive_filename"]).name, md5=r["md5sum"],
                       dq_md5=dq["md5sum"] if dq else None, season=ep, band=r["ifilter"][:1], utc=r["dateobs_center"],
                       exptime=r["exposure"], proposal=r["proposal"], radec_deg=xy.tolist(), cov_en_arcsec2=c.tolist(),
                       sigma_major_arcsec=float(np.sqrt(np.linalg.eigvalsh(c)[-1])))
            if hit is None:
                rec["status"] = "position not on a CCD"
                return rec
            rec["ccds"] = [dict(hdu=hit[0], ext=hit[1], x=hit[2], y=hit[3])]
            retrieve(r["md5sum"], hit[0], a.pixels / f"img_{r['md5sum']}.fits")
            if dq:
                retrieve(dq["md5sum"], hit[0], a.pixels / f"dq_{dq['md5sum']}.fits")
            print(ep, key, rec["band"], r["exposure"], hit[1], "sig %.3f" % rec["sigma_major_arcsec"], flush=True)
            return rec
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(8) as pool:
            for rec in pool.map(one, cand):
                (targets if "ccds" in rec else log).append(rec)
    a.out.write_text(json.dumps(dict(targets=targets, log=log), indent=1) + "\n")


if __name__ == "__main__":
    main()
