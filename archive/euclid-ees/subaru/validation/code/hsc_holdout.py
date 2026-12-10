"""Prepare the Oct 14 HSC holdout and 2019 known-field reprocessing."""
import argparse
import json
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS

from frozen import HERE, project, ELLIPSE, SITE_FLOOR, digest

BAD = ("BAD","SAT","INTRP","CR","EDGE","SUSPECT","NO_DATA","BRIGHT_OBJECT","CROSSTALK","UNMASKEDNAN")


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--previous-work",type=Path,required=True)
    ap.add_argument("--kernel",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    orbit=json.loads((HERE/"results/frozen_orbit.json").read_text())
    tasks=[]
    for folder,night in (("warps","2020-10-14"),("linked-warps","2019-10-02")):
        for f in sorted((a.previous_work/folder).glob("*/warp-*.json")):
            row=json.loads(f.read_text())
            if row["utc"].startswith(night) and row["filter"]=="r2" and row["exposure_s"]>=60:
                tasks.append((f.with_suffix(".fits"),row))
    mjd,ix=np.unique([r["mjd_utc"] for f,r in tasks],return_inverse=True)
    pos,cvs,alt=project(orbit,a.kernel,Time(mjd,format="mjd",scale="utc"),"subaru")
    summary=[]
    predictors={}
    for (f,r),j in zip(tasks,ix):
        ra,dec=pos[j]
        cv=cvs[j]
        e=np.sqrt(np.linalg.eigvalsh(cv+np.eye(2)*SITE_FLOOR**2))*ELLIPSE
        radius=e[-1]+20
        record=dict(r,previous_tile=f.parent.name,nominal_radec_deg=pos[j].tolist(),files=[])
        with fits.open(f) as h:
            hs={k.header.get("EXTTYPE"):k for k in h[1:]}
            i,m=hs["IMAGE"],hs["MASK"]
            w=WCS(i.header).celestial
            x,y=(float(k) for k in w.world_to_pixel_values(ra,dec))
            ny,nx=i.data.shape
            rpx=radius/.168
            isec=np.s_[max(0,int(y-rpx)):min(ny,max(0,int(y+rpx)+1)),
                       max(0,int(x-rpx)):min(nx,max(0,int(x+rpx)+1))]
            flag=sum(1<<m.header[f"MP_{k}"] for k in BAD if f"MP_{k}" in m.header)
            bad=((m.data & flag)!=0)|~np.isfinite(i.data)
            ok=np.count_nonzero(~bad[isec])
            record.update(local_usable_pixels=int(ok),arcsec_prefilter_radius=float(radius))
            if ok>=500:
                label=f'HSC-{r["visit"]}'
                final=a.out/f"{label}-{f.parent.name}.fits"
                ph=h[0].header.copy()
                ph["HSCZP"]=r["zp_ab"]
                fits.HDUList([fits.PrimaryHDU(header=ph),fits.ImageHDU(i.data,i.header,name="SCI"),
                    fits.ImageHDU(bad.astype("i2"),name="MASK")]).writeto(final,overwrite=True)
                predictors[label]=dict(site="subaru",utc=r["utc"],mjd_utc=r["mjd_utc"],
                    ra_deg=float(ra),dec_deg=float(dec),sky_cov_arcsec2=cv.tolist(),
                    operational_minor_arcsec=float(e[0]),operational_major_arcsec=float(e[1]),
                    alternate_radec_deg={k:v[j].tolist() for k,v in alt.items()},
                    productID=label,energy_bandpassName="r.HSCr2")
                record["files"].append(dict(file=final.name,sha256=digest(final)))
        summary.append(record)
    (a.out/"hsc-predictions.json").write_text(json.dumps(list(predictors.values()),indent=2)+"\n")
    (a.out/"hsc-coverage.json").write_text(json.dumps(summary,indent=2)+"\n")
    print("Subaru candidate warp tiles",len(tasks),"unique usable visits",len(predictors))


if __name__=="__main__":
    main()
