"""Check HSC warp WCS against proper-motion-propagated Gaia DR3 sources."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path

from astropy.time import Time
import numpy as np
import requests
from scipy.spatial import cKDTree
import sep

from search import metadata, NIGHTS, read_images, robust_sigma


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--warps",type=Path,required=True)
    p.add_argument("--gaia",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if not a.gaia.exists():
        q=("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,parallax,ref_epoch "
           "FROM gaiadr3.gaia_source WHERE "
           "1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',9.925,4.692,0.135)) "
           "AND phot_g_mean_mag BETWEEN 14 AND 20.3")
        r=requests.get("https://gea.esac.esa.int/tap-server/tap/sync",
                       params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q),timeout=55)
        r.raise_for_status()
        a.gaia.write_text(r.text)
    with a.gaia.open() as f:
        catalog=[r for r in csv.DictReader(f) if r["pmra"] and r["pmdec"]]
    keys=("ra","dec","pmra","pmdec","ref_epoch")
    ra,de,pmra,pmde,ref=np.array([[float(r[k]) for k in keys] for r in catalog]).T
    cos=np.cos(np.deg2rad(4.7))
    results={}
    bynight=defaultdict(list)
    for tile,rows in metadata(a.warps).items():
        if tile not in ("core00","core01","core02"):
            continue
        for visit,r in rows.items():
            day=r["utc"][:10]
            if day not in NIGHTS or r["exposure_s"]!=150:
                continue
            im,good,w=read_images(a.warps/tile/f"warp-{visit}.fits")
            if good.sum()<1000:
                continue
            noise=robust_sigma(im[good])
            if not np.isfinite(noise) or noise<=0:
                continue
            im=np.where(good,im-np.median(im[good]),0).astype("f4")
            src=sep.extract(im,10.,err=noise,mask=~good,minarea=6)
            clean=(src["peak"]>20*noise)&(src["flag"]==0)&(src["b"]>.65*src["a"])
            r1,d1=w.pixel_to_world_values(src["x"][clean],src["y"][clean])
            years=Time(r["mjd_utc"],format="mjd",scale="utc").jyear-ref
            g=np.c_[(ra*cos+pmra*years/3.6e6)*3600,(de+pmde*years/3.6e6)*3600]
            obs=np.c_[r1*cos*3600,d1*3600]
            dist,ix=cKDTree(g).query(obs,distance_upper_bound=.45)
            m=np.isfinite(dist)
            if not m.any():
                continue
            offset=obs[m]-g[ix[m]]
            bynight[day].extend((catalog[i]["source_id"],v.tolist()) for i,v in zip(ix[m],offset))
            results[f"{tile}:{visit}"]=dict(n=len(offset),median_en_arcsec=np.median(offset,axis=0).tolist())
    summary={}
    for day,array in bynight.items():
        vals=defaultdict(list)
        for key,v in array:
            vals[key].append(v)
        o=np.array([np.median(v,axis=0) for v in vals.values()])
        summary[day]=dict(unique_gaia_sources=len(o),total_residuals=len(array),
                          median_hsc_minus_gaia_en_arcsec=np.median(o,axis=0).tolist(),
                          mad_en_arcsec=[robust_sigma(x) for x in o.T])
    out=dict(gaia_catalog_size=len(ra),night_summary=summary,per_cutout_visit=results)
    a.out.write_text(json.dumps(out,indent=2)+"\n")
    print(summary)


if __name__=="__main__":
    main()
