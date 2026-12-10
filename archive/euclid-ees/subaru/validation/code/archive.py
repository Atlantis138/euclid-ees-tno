"""Query public archives along the frozen orbit and calculate exposure-specific predictions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import io
import json
from pathlib import Path

import numpy as np
import requests
from astropy.time import Time
from scipy.interpolate import CubicSpline
from scipy.spatial import ConvexHull, QhullError

from frozen import HERE, ELLIPSE, SITE_FLOOR, project

CADC = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync"
NOIR = "https://astroarchive.noirlab.edu/api/adv_search/find/"
FILE_FIELDS = ["archive_filename","md5sum","ra_center","dec_center","dateobs_center","exposure",
               "ifilter","proposal","proc_type","prod_type","OBJECT","caldat","release_date","seeing"]
CADC_FIELDS = """o.observationID,p.productID,p.calibrationLevel,o.proposal_id,o.instrument_name,
 p.time_bounds_lower,p.time_bounds_upper,p.time_exposure,p.energy_bandpassName,p.position_bounds,
 p.position_resolution,p.metrics_magLimit,p.dataRelease"""


def get_cadc(query):
    r=requests.get(CADC,params=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),
                   timeout=(12,100))
    if r.status_code != 200:
        return dict(http=r.status_code,error=r.text[:1300],query=query)
    rows=list(csv.DictReader(io.StringIO(r.text)))
    return dict(http=r.status_code,rows=rows,query=query)


def decam(year):
    q=dict(outfields=FILE_FIELDS,search=[["caldat",f"{year}-01-01",f"{year}-12-31"],
            ["instrument","decam"],["ra_center",9,20],["dec_center",2,12],
            ["proc_type","instcal"],["obs_type","object"]])
    r=requests.post(NOIR,params={"limit":0},json=q,timeout=(15,120))
    if r.status_code not in (200,201):
        return dict(http=r.status_code,error=r.text[:1600],query=q)
    data=r.json()
    return dict(http=r.status_code,query=q,metadata=data[:1],rows=data[1:])


def cadc_sweep(ephemerides, instrument, site, start, stop):
    d0,d1=Time([start,stop],scale="utc").mjd
    tab=sorted((r for r in ephemerides if r["site"]==site),key=lambda r:r["utc"])
    ts=Time([r["utc"] for r in tab]).mjd
    xyz=np.array([[float(r[k]) for k in ("ra_deg","dec_deg","operational_major_arcsec",
                                        "max_alternate_offset_arcsec")] for r in tab])
    center=CubicSpline(ts,xyz,axis=0)
    clauses=[]
    for lo in np.arange(d0,d1,45):
        hi=min(lo+45,d1)
        a=center(np.linspace(lo,hi,21))
        margin=max(a[:,2:].max()/3600,.012)+.038
        ra0,dec0=a[:,:2].min(0)-margin
        ra1,dec1=a[:,:2].max(0)+margin
        clauses.append(f"(p.time_bounds_lower BETWEEN {lo:.4f} AND {hi:.4f} AND "
                       f"INTERSECTS(POLYGON('ICRS',{ra0:.6f},{dec0:.6f},{ra1:.6f},{dec0:.6f},"
                       f"{ra1:.6f},{dec1:.6f},{ra0:.6f},{dec1:.6f}),p.position_bounds)=1)")
    inst,coll,level = ("MegaPrime","CFHT",2) if instrument=="MegaPrime" else ("HSC","SUBARU",1)
    query=(f"SELECT {CADC_FIELDS} FROM caom2.Observation o JOIN caom2.Plane p ON o.obsID=p.obsID "
           f"WHERE o.collection='{coll}' AND o.instrument_name='{inst}' AND p.calibrationLevel={level} "
           f"AND ({' OR '.join(clauses)})")
    return get_cadc(query)


def assoc(row, site):
    if site=="decam":
        utc=Time(row["dateobs_center"],scale="utc").mjd
        return float(utc),float(row["ra_center"]),float(row["dec_center"])
    return (float(row["time_bounds_lower"])+float(row["time_bounds_upper"]))/2,None,None


def polygon_distance(value, ra, dec):
    if not value or not value.lower().startswith("polygon"):
        return None
    xy=np.array(value.split()[1:],dtype=float).reshape(-1,2)
    tangent=(xy-[ra,dec])*[np.cos(np.deg2rad(dec))*3600,3600]
    try:
        hull=ConvexHull(tangent)
    except QhullError:
        return None
    eq=hull.equations
    if np.all(eq[:,2]<=0):
        return 0.
    a=tangent[hull.vertices]
    b=np.roll(a,-1,axis=0)-a
    t=np.clip(-np.einsum("ij,ij->i",a,b)/np.sum(b*b,axis=1),0,1)
    return float(np.linalg.norm(a+t[:,None]*b,axis=1).min())


def predicted(site, rows, frozen, kernel):
    if not rows:
        return []
    a=[assoc(r,site) for r in rows]
    mjd=np.array([t[0] for t in a])
    unique, inv=np.unique(mjd,return_inverse=True)
    times=Time(unique,format="mjd",scale="utc")
    p,cv,alt=project(frozen,kernel,times,site)
    result=[]
    for raw,j,(_,ra0,dec0) in zip(rows,inv,a):
        ra,dec=p[j]
        s,vec=np.linalg.eigh(cv[j]+np.eye(2)*SITE_FLOOR**2)
        major=ELLIPSE*np.sqrt(s[-1])
        if site=="decam":
            distance=3600*np.hypot((ra-ra0)*np.cos(np.deg2rad(dec)),dec-dec0)
            if distance > 1.20*3600 + major:
                continue
            foot=dict(boresight_distance_arcsec=float(distance))
        else:
            dist=polygon_distance(raw["position_bounds"],ra,dec)
            alternate={k:polygon_distance(raw["position_bounds"],*xy[j]) for k,xy in alt.items()}
            matches=[v for v in alternate.values() if v is not None]
            if dist is not None and dist > major and (not matches or min(matches)>30.):
                continue
            foot=dict(nominal_footprint_distance_arcsec=dist,alternate_footprint_distances_arcsec=alternate)
        result.append(dict(raw,site=site,utc=times.isot[j],mjd_utc=float(unique[j]),
                           ra_deg=float(ra),dec_deg=float(dec),sky_cov_arcsec2=cv[j].tolist(),
                           operational_major_arcsec=float(major),operational_minor_arcsec=float(ELLIPSE*np.sqrt(s[0])),
                           angle_deg=float(np.rad2deg(np.arctan2(vec[1,-1],vec[0,-1]))),
                           alternate_radec_deg={k:v[j].tolist() for k,v in alt.items()},**foot))
    return sorted(result,key=lambda r:r["mjd_utc"])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--mode",choices=["decam","cfht","subaru"],required=True)
    p.add_argument("--frozen",type=Path,default=HERE/"results/frozen_orbit.json")
    p.add_argument("--years",nargs="+",type=int,help="Override years for DECam, or use annual CFHT retry queries")
    p.add_argument("--retry-failed",action="store_true")
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    frozen=json.loads(args.frozen.read_text())
    eph=list(csv.DictReader((HERE/"results/frozen_ephemerides.csv").open()))
    suffix=""
    if args.mode=="decam":
        tasks=[(str(y),lambda y=y:decam(y)) for y in (args.years or (2024,2025))]
        if args.years:
            suffix="-"+str(args.years[0])
    elif args.mode=="cfht" and args.years:
        suffix="-retry"
        tasks=[(f"retry-{y}",lambda y=y:cadc_sweep(
            eph,"MegaPrime","cfht",f"{y}-01-01",f"{y+1}-01-01")) for y in args.years]
    elif args.mode=="cfht":
        tasks=[(f"{y}-{min(y+2,2020)}",lambda y=y:cadc_sweep(
            eph,"MegaPrime","cfht",f"{y}-01-01",f"{min(y+3,2021)}-01-01")) for y in range(2003,2021,3)]
    else:
        tasks=[("2021",lambda:cadc_sweep(eph,"HSC","subaru","2021-01-01","2022-01-01")),
               ("2014-2016",lambda:cadc_sweep(eph,"HSC","subaru","2014-01-01","2016-06-03"))]
    def run(named):
        name,fn=named
        path=args.out/f"{args.mode}-{name}.json"
        try:
            cached=json.loads(path.read_text()) if path.exists() else None
            resp=fn() if cached is None or (args.retry_failed and "rows" not in cached) else cached
        except requests.RequestException as e:
            resp=dict(error=type(e).__name__)
        path.write_text(json.dumps(resp,ensure_ascii=False)+"\n")
        rows=resp.get("rows",[])
        print(args.mode,name,resp.get("http"),len(rows),resp.get("error",""),flush=True)
        return rows
    with ThreadPoolExecutor(3) as pool:
        rows=[r for results in pool.map(run,tasks) for r in results]
    pos=predicted(args.mode,rows,frozen,args.kernel)
    (args.out/f"{args.mode}{suffix}-exposures.json").write_text(json.dumps(pos,indent=2)+"\n")
    print(args.mode,"predicted footprint candidates",len(pos),flush=True)


if __name__=="__main__":
    main()
