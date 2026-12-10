"""Produce nightly Subaru ephemerides and propagated 2023+2020 covariance."""
import argparse
import csv
import json
from pathlib import Path

from astropy import units as u
from astropy.coordinates import solar_system_ephemeris
from astropy.time import Time
import numpy as np

from link import RV_SCALE
from orbit import model, propagate


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--orbit",type=Path,required=True)
    ap.add_argument("--kernel",type=Path,required=True)
    ap.add_argument("--cache",type=Path,required=True)
    ap.add_argument("--start",default="2021-08-01T11:00:00")
    ap.add_argument("--days",type=int,default=153)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    d=json.loads(a.orbit.read_text())
    dates=Time(a.start,scale="utc")+np.arange(a.days)*u.day
    with solar_system_ephemeris.set(str(a.kernel)):
        transform,*_=model("P1-574",False,"2023-12-31T01:33:00",a.cache,return_problem=True)
        p=np.array(d["parameters"])
        # State ensemble = mean plus symmetric one-covariance-direction steps.
        L=np.linalg.cholesky(d["covariance"])
        samples=np.vstack([p,p+L.T,p-L.T])
        physical=np.array([np.concatenate(transform(q[:5],q[5]*RV_SCALE)) for q in samples])
        predicted=propagate(physical,d["t0_tdb"],dates)
    with a.out.open("w") as f:
        w=csv.writer(f)
        w.writerow(["utc","ra_deg","dec_deg","sigma_major_arcsec","sigma_minor_arcsec"])
        for t,r in zip(dates,predicted.transpose(1,0,2)):
            inc=(r[1:7]-r[7:])/2*np.array([3600*np.cos(np.deg2rad(r[0,1])),3600])
            std=np.sqrt(np.linalg.eigvalsh(inc.T@inc))[::-1]
            w.writerow([t.isot,*r[0],*std])


if __name__=="__main__":
    main()
