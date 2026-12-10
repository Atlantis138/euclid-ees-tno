"""Create and propagate the frozen previous-stage orbit, without using new pixels."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, solar_system_ephemeris
from astropy.time import Time

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE.parent / "code"))
from orbit import model, prepare_dynamics, propagate, topocenter, SUBARU, W84

SITES = {
    "decam": W84,
    "subaru": SUBARU,
    "cfht": EarthLocation.from_geodetic(-155.4691*u.deg, 19.8253*u.deg, 4204*u.m),
    "ps1": EarthLocation.from_geodetic(-156.257*u.deg, 20.707*u.deg, 3055*u.m),
}
KERNEL_SHA = "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
SITE_FLOOR = .25
ELLIPSE = 3.44


def digest(path):
    return hashlib.file_digest(path.open("rb"), "sha256").hexdigest()


def snapshot(kernel):
    path = HERE.parent / "results/linked_orbit.json"
    previous = json.loads(path.read_text())
    if digest(kernel) != KERNEL_SHA:
        raise ValueError("Unexpected DE440s checksum")
    with solar_system_ephemeris.set(str(kernel)):
        state, *_ = model("P1-574", False, "2023-12-31T01:33:00",
                          HERE.parent/"results/horizons", return_problem=True)
        p = np.asarray(previous["parameters"])
        L = np.linalg.cholesky(previous["covariance"])
        perturbations = np.vstack([p,p+L.T,p-L.T])
        samples = np.array([np.concatenate(state(q[:5],q[5]*.001)) for q in perturbations])
    np.testing.assert_allclose(samples[0],previous["state"],rtol=0,atol=1e-11)
    return dict(source_commit="e29e54545e3ad8f72623d0b4f224612507acb9bd",
                source_sha256=digest(path), kernel_sha256=KERNEL_SHA,
                t0_tdb=previous["t0_tdb"], state=previous["state"],
                fit_parameters=previous["parameters"], fit_covariance=previous["covariance"],
                symmetric_states=samples.tolist(),
                alternatives={k:{j:v[j] for j in ("t0_tdb","state")} for k,v in previous["alternatives"].items()},
                site_error_arcsec=SITE_FLOOR, ellipse_sigma=ELLIPSE)


def project(snapshot, kernel, times, site, alternatives=True):
    """Return nominal RA/Dec, 2D covariance, and all named alternate predictions."""
    def geometry(t0):
        # Include the integration origin in the planetary interpolation domain
        # when every requested observation occurs on one side of that origin.
        extended = Time(np.r_[times.tdb.jd, t0-1.1, t0+1.1],format="jd",scale="tdb")
        end,start,mass,spl,_=prepare_dynamics(t0,extended)
        return end,start,mass,spl,topocenter(times,SITES[site])

    with solar_system_ephemeris.set(str(kernel)):
        t0=snapshot["t0_tdb"]
        a=propagate(snapshot["symmetric_states"],t0,times,dynamics=geometry(t0))
        pos=a[0]
        f=np.stack([np.cos(np.deg2rad(pos[:,1])),np.ones(len(pos))],axis=-1)*3600
        j=(a[1:7]-a[7:])/2*f
        cov=np.einsum("imd,ime->mde",j,j)
        different={}
        if alternatives:
            for key,row in snapshot["alternatives"].items():
                t0=row["t0_tdb"]
                different[key]=propagate(row["state"],t0,times,dynamics=geometry(t0))[0]
    return pos,cov,different


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--kernel",type=Path,required=True)
    cli.add_argument("--out",type=Path,default=HERE/"results")
    a=cli.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    d=snapshot(a.kernel)
    (a.out/"frozen_orbit.json").write_text(json.dumps(d,indent=2)+"\n")
    schedules=[("decam","2024-01-01T05:00:00",366+365,2),
               ("subaru","2021-01-01T11:00:00",365,2),
               ("subaru","2014-01-01T11:00:00",366+366+365+365+365+365,5),
               ("cfht","2003-01-01T11:00:00",365*18+5,12),
               ("ps1","2009-01-01T11:00:00",365*7+1,10)]
    with (a.out/"frozen_ephemerides.csv").open("w") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(["site","utc","ra_deg","dec_deg","formal_major_arcsec","formal_minor_arcsec",
                    "operational_major_arcsec","operational_minor_arcsec","angle_east_through_north_deg",
                    "max_alternate_offset_arcsec"])
        for site,start,days,step in schedules:
            ts=Time(start,scale="utc")+np.arange(0,days,step)*u.day
            pos,cov,different=project(d,a.kernel,ts,site)
            val,v=np.linalg.eigh(cov)
            alt=np.stack(list(different.values()))
            offsets=(alt-pos)*np.stack([np.cos(np.deg2rad(pos[:,1])),np.ones(len(pos))],axis=1)*3600
            for t,xy,s,vec,dx in zip(ts.utc.isot,pos,val[:,::-1],v,offsets.transpose(1,0,2)):
                w.writerow([site,t,*xy,*np.sqrt(s),*(ELLIPSE*np.sqrt(s+SITE_FLOOR**2)),
                            np.rad2deg(np.arctan2(vec[1,-1],vec[0,-1])),
                            np.linalg.norm(dx,axis=1).max()])


if __name__=="__main__":
    main()
