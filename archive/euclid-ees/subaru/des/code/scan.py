"""Search frozen DES corridors and evaluate detections by independent UTC night."""
import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import sys

from astropy.io import fits
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT.parent/"validation/code"))
from frozen import ELLIPSE
from imaging import COLORS, exposures, extract, offsets, process, sigma, static_catalog, summarize

SHIFTS=(-30.,-24.,-19.,-15.,-12.,-9.,-6.,6.,9.,12.,15.,19.,24.,30.)
REFERENCE_MAG=24.36


def prepare(inputs, catalog, halo=True, cfht_header=False):
    frames, records=[],[]
    for path,row in inputs:
        item,meta=process(path,row,catalog,halo=halo)
        if item is not None:
            row,w,img,noise,zp,shift,masks,seeing,fn=item
            with fits.open(path) as h:
                hdr=h["SCI"].header
                hdr_zp=hdr.get("MAGZERO",h[0].header.get("MAGZERO"))
                if cfht_header and row["site"]=="cfht" and hdr.get("PHOT_C") and hdr.get("EXPTIME",0)>0:
                    hdr_zp=float(hdr["PHOT_C"])+2.5*np.log10(float(hdr["EXPTIME"]))
                meta["fits_has_dq_mask"]=bool(h[0].header.get("HASMASK",False))
            meta["independent_header_zp"]=hdr_zp
            if zp is None and hdr_zp is not None and 25.<hdr_zp<35.:
                zp=float(hdr_zp)-COLORS[row["band"]]
                meta["zeropoint_ab"]=float(hdr_zp)
                meta["five_sigma_r_equiv"]=float(zp-2.5*np.log10(5*noise))
                meta["calibration_origin"]="CFHT Elixir count-rate fallback" if row["site"]=="cfht" else "DES header fallback"
            else:
                meta["calibration_origin"]="Legacy Surveys stars" if zp is not None else "unavailable"
            frames.append((row,w,img,noise,zp,shift,masks,seeing,fn))
        records.append(meta)
    return frames,records


def score(frames, points, control=0.):
    e=extract(frames,points,control=control)
    bynight=defaultdict(dict)
    for b,val in e.items():
        bynight[val[0]["utc"][:10]][b]=val
    ns=sorted(bynight)
    allp=summarize(e,len(points))
    vals={k:np.array([summarize(bynight[n],len(points))[k][0] for n in ns])
          for k in ("z","count","model_snr")}
    allp.update(night_z=vals["z"],night_model_snr=vals["model_snr"],
                night_count=vals["count"],night_names=ns,per_visit=e)
    return allp


def evaluator(stat, cent, scales, area, injected=False):
    z0=stat["z"][0] + (stat["model_snr"][0] if injected else 0.)
    zn=stat["night_z"]+(stat["night_model_snr"] if injected else 0.)
    joint=(z0-cent[0])/scales[0]
    nights=(zn-cent[1][:,None])/scales[1][:,None]
    model=stat["model_snr"][0]
    phot=np.divide(z0,model,where=model>0,out=np.zeros_like(z0))
    stage=(joint>=6.)&(((nights>=2.5)&(stat["night_count"]>0)).sum(0)>=2)&area
    maggate=stage&(phot>=10**(-.4))&(phot<=10**.4)
    return joint,nights,stage,maggate,phot


def peaks_for_grid(frames, points, stat, quals, area, limit=8):
    joint,nz,stage,mag,phot=quals
    out=[]
    indexes=np.flatnonzero(area)
    if not len(indexes):
        return out
    radius_scale=np.array([max(f[0]["operational_major_arcsec"] for f in frames),
                           max(f[0]["operational_minor_arcsec"] for f in frames)])/ELLIPSE
    def take(j):
        v=[]
        for source,(r,vals,m,geom) in stat["per_visit"].items():
            e=offsets(r,points[j:j+1],[1.,0.])[0]
            xy=np.array([r["ra_deg"],r["dec_deg"]])+e/[3600*np.cos(np.deg2rad(r["dec_deg"])),3600]
            v.append(dict(exposure=source,utc=r["utc"],band=r["band"],
                          nominal_radec_deg=[r["ra_deg"],r["dec_deg"]],trial_radec_deg=xy.tolist(),
                          trial_offset_east_north_arcsec=e.tolist(),
                          raw_snr=float(vals[j]) if np.isfinite(vals[j]) else None,
                          expected_r2436_snr=float(m[j]) if np.isfinite(m[j]) else None,
                          background_calibrated=bool(np.isfinite(m[j])), geometric_pixel=bool(geom[j])))
        return dict(grid_index=int(j),uv_sigma=points[j].tolist(),joint_snr=float(joint[j]),
                    night_snr=nz[:,j].tolist(),night_visits=stat["night_count"][:,j].tolist(),
                    mag_r_equiv=float(REFERENCE_MAG-2.5*np.log10(phot[j])) if phot[j]>0 else None,
                    passes_snr=bool(stage[j]),passes_photometric_gate=bool(mag[j]),visits=v)
    for j in indexes[np.argsort(joint[indexes])[::-1]]:
        if any(np.linalg.norm((points[j]-p["uv_sigma"])*radius_scale)<1.45 for p in out):
            continue
        out.append(take(j))
        if len(out)>=limit:
            break
    return out


def search(frames,year,out,label="DES"):
    major=max(f[0]["operational_major_arcsec"] for f in frames)
    minor=max(f[0]["operational_minor_arcsec"] for f in frames)
    u=np.linspace(-ELLIPSE,ELLIPSE,2*int(np.ceil(major/.40))+1)
    v=np.linspace(-ELLIPSE,ELLIPSE,max(13,2*int(np.ceil(minor/.16))+1))
    U,V=np.meshgrid(u,v);pts=np.c_[U.ravel(),V.ravel()]
    inside=np.linalg.norm(pts,axis=1)<=ELLIPSE
    stat=score(frames,pts)
    usable=inside&(stat["count"][0]>0)
    two=inside&((stat["night_count"]>0).sum(0)>=2)
    qc=[]
    for q in SHIFTS:
        c=score(frames,pts,control=q)
        c.pop("per_visit")
        qc.append(c)
    z=np.concatenate([m["z"][0][inside&(m["count"][0]>0)] for m in qc])
    n=[np.concatenate([m["night_z"][k][inside&(m["night_count"][k]>0)] for m in qc])
       for k in range(len(stat["night_names"]))]
    cent=(float(np.median(z)) if len(z) else 0.,
          np.array([np.median(a) if len(a) else 0. for a in n]))
    scales=(max(1.,sigma(z)) if len(z) else 1.,
            np.array([max(1.,sigma(a)) if len(a) else 1. for a in n]))
    marks=evaluator(stat,cent,scales,inside)
    z,nz,stage,mag,phot=marks
    tests=[]
    for q,c in zip(SHIFTS,qc):
        zc,nc,sc,mc,_=evaluator(c,cent,scales,inside)
        m=inside&((c["night_count"]>0).sum(0)>=2)
        tests.append(dict(north_arcsec=q,grid_in_two_nights=int(m.sum()),
                          max_joint_snr=float(zc[m].max()) if m.any() else None,
                          snr_gate_points=int(sc.sum()),photometric_gate_points=int(mc.sum())))
    low=stat["model_snr"][0][usable]/scales[0]
    ideal_depth=REFERENCE_MAG+2.5*np.log10(low/5)
    inject=evaluator(stat,cent,scales,inside,injected=True)
    max_img=peaks_for_grid(frames,pts,stat,marks,two if two.any() else usable)
    peak_gate=peaks_for_grid(frames,pts,stat,marks,mag)
    result=dict(year=year,scaled_major_step_arcsec=major*(u[1]-u[0])/ELLIPSE,
                scaled_minor_step_arcsec=minor*(v[1]-v[0])/ELLIPSE,
                full_grid_points=int(inside.sum()),grid_science_pixels=int((inside&(stat["raw_count"]>0)).sum()),
                grid_calibrated_pixels=int(usable.sum()),grid_two_nights=int(two.sum()),
                dates=stat["night_names"],night_exposures={k:len({f[0]["source"] for f in frames
                    if f[0]["utc"].startswith(k)}) for k in stat["night_names"]},
                night_grid_with_data={k:int((inside&(stat["night_count"][j]>0)).sum())
                                      for j,k in enumerate(stat["night_names"])},
                median_5sigma_r_equiv=float(np.median(ideal_depth)) if len(ideal_depth) else None,
                depth_quantiles_5sigma=np.percentile(ideal_depth,[10,50,90]).tolist() if len(ideal_depth) else [],
                maximum_expected_snr_r2436=float(low.max()) if len(low) else None,
                empirical_joints=[cent[0],scales[0]],
                empirical_by_night=[cent[1].tolist(),scales[1].tolist()],
                threshold_points=int(stage.sum()),threshold_photometric_points=int(mag.sum()),
                best_peaks=max_img,passing_peaks=peak_gate,controls=tests,
                injections_matched_samples=dict(
                    full_tested=int(inside.sum()),two_nights_tested=int(two.sum()),
                    snr_recovered=int(inject[2].sum()),photometric_recovered=int(inject[3].sum())))
    out.mkdir(parents=True,exist_ok=True)
    f,(ax,bx)=plt.subplots(2,1,figsize=(9.6,5.9),layout="constrained")
    for a,m,title,vmin,vmax,c in [
        (ax,(stat["night_count"]>0).sum(0),"Nights with calibrated unmasked pixels",0,len(stat["night_names"]),"viridis"),
        (bx,z,"Joint empirical matched-filter S/N",-6,6,"RdBu_r")]:
        masked=~inside if a is ax else ~(two if two.any() else usable)
        g=a.imshow(np.ma.array(m,mask=masked).reshape(U.shape),origin="lower",aspect="auto",
                   extent=[u[0],u[-1],v[0],v[-1]],cmap=c,vmin=vmin,vmax=vmax)
        f.colorbar(g,ax=a)
        a.set(xlabel="Major-axis offset (σ)",ylabel="Minor-axis offset (σ)",title=title)
        a.plot(0,0,"k+",markersize=8)
        for p in peak_gate:a.plot(*p["uv_sigma"],"x",color="#e59d22")
    f.suptitle(f"{label} {year} · orbit search")
    f.savefig(out/"search.png",dpi=156)
    plt.close(f)
    np.savez_compressed(out/"grid.npz",points=pts,inside=inside,joint_snr=z,night_snr=nz,usable=usable,
                        two_nights=two,photo_gate=mag,model_snr=stat["model_snr"][0],night_counts=stat["night_count"])
    return result,pts,stat,cent,scales,inside


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--year",required=True)
    p.add_argument("--site",choices=("decam","cfht"),default="decam")
    p.add_argument("--predictions",type=Path)
    p.add_argument("--bands",nargs="+",default=("r","i","gri"))
    p.add_argument("--cfht-header",action="store_true",help="Use the exposure-scaled Elixir PHOT_C fallback")
    p.add_argument("--compact-mask",action="store_true")
    a=p.parse_args()
    inputs=[(path,row) for path,row in exposures(a.site,a.predictions,a.work)
            if row["utc"].startswith(a.year) and row["band"] in a.bands]
    if not inputs:
        p.error("no science crops")
    a.out.mkdir(parents=True,exist_ok=True)
    distinct={row["source"]:row for _,row in inputs}
    table=static_catalog(list(distinct.values()),a.out/"reference.npy")
    frames,recs=prepare(inputs,table,halo=not a.compact_mask,cfht_header=a.cfht_header)
    if not frames:
        raise ValueError("no usable science crops")
    result,*_=search(frames,a.year,a.out,label="DES" if a.site=="decam" else "CFHT")
    (a.out/"scan.json").write_text(json.dumps(result,indent=2)+"\n")
    (a.out/"calibration.json").write_text(json.dumps(recs,indent=2)+"\n")
    print(json.dumps({k:v for k,v in result.items() if k not in ("best_peaks","passing_peaks","controls")}),flush=True)
    print("Peaks",[(round(k["joint_snr"],2),k["night_snr"],k["mag_r_equiv"])
                   for k in result["passing_peaks"]],flush=True)


if __name__=="__main__":
    main()
