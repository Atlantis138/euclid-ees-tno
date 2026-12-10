"""Link historical HSC astrometry and the 2023 short arc, with holdout tests."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy import units as u
from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
from astropy.time import Time
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from orbit import GM, model, prepare_dynamics, propagate

RV_SCALE = .001


def elements(state, time):
    def sun(t):
        return get_body_barycentric("sun", Time(t,format="jd",scale="tdb")).xyz.to_value(u.au)
    p = state[:3]-sun(time)
    v = state[3:]-(sun(time+.01)-sun(time-.01))/.02
    eps = np.deg2rad(23.439291111)
    rot = np.array([[1,0,0],[0,np.cos(eps),np.sin(eps)],[0,-np.sin(eps),np.cos(eps)]])
    p,v=rot@p,rot@v
    h=np.cross(p,v)
    e=np.cross(v,h)/GM-p/np.linalg.norm(p)
    a=1/(2/np.linalg.norm(p)-v@v/GM)
    return np.array([a,np.linalg.norm(e),np.rad2deg(np.arccos(h[2]/np.linalg.norm(h))),
                     a*(1-np.linalg.norm(e)),a*(1+np.linalg.norm(e))])


def run(args, e_floor, d_floor, hsc_floor, drop=-1, decam=True, stacks=False):
    survey = [r for r in csv.DictReader(args.astrometry.open()) if r["peak"]=="1"]
    dates = Time([r["utc"] for r in survey],scale="utc")
    sky = np.array([[float(r[k]) for k in ("ra_deg","dec_deg")] for r in survey])
    state, modern, y2023, cov2023, meta, _, _ = model(
        "P1-574",stacks,args.decam,args.cache,e_floor,d_floor,return_problem=True)
    dyn=prepare_dynamics(meta["t0_tdb"],dates)
    use=np.arange(len(survey))!=drop
    c2023=cholesky(cov2023 if decam else cov2023[:-1,:-1],lower=True)
    c_hsc=cholesky(np.eye(use.sum())*hsc_floor**2 + .040**2,lower=True)
    scale = np.stack([np.cos(np.deg2rad(sky[:,1]))*3600,np.full(len(sky),3600)],axis=1)

    def physical(p):
        return np.concatenate(state(p[:5],p[5]*RV_SCALE))

    def old(p):
        return propagate(physical(p),meta["t0_tdb"],dates,dynamics=dyn)[0]

    def residuals(p):
        now=(modern(p[:5],p[5]*RV_SCALE)-y2023)
        recent=solve_triangular(c2023,now if decam else now[:-1],lower=True)
        hist=solve_triangular(c_hsc,((old(p)-sky)*scale)[use],lower=True)
        return np.r_[recent.ravel(),hist.ravel()]

    def jacobian(p):
        # Fixed centered steps avoid a zero-relative-step failure at v_rad=0.
        steps = np.diag([2e-4,2e-4,2e-5,2e-5,1e-4,2e-5])
        return np.column_stack([(residuals(p+d)-residuals(p-d))/2/d.max() for d in steps])

    initial=[2.54,1.08,11.54,4.94,43.09,0.]
    fit=least_squares(residuals,initial,jac=jacobian,x_scale="jac",
                      xtol=5e-9,ftol=5e-9,gtol=1e-6)
    cov=np.linalg.inv(fit.jac.T@fit.jac)
    oldres=((old(fit.x)-sky)*scale)
    newres=modern(fit.x[:5],fit.x[5]*RV_SCALE)-y2023
    el=elements(physical(fit.x),meta["t0_tdb"])
    return dict(t0_tdb=meta["t0_tdb"], parameters=fit.x.tolist(), state=physical(fit.x).tolist(),
                chi2=float(fit.fun@fit.fun), dof=len(fit.fun)-6,
                old_residual_en_arcsec=oldres.tolist(), new_residual_en_arcsec=newres.tolist(),
                hsc_dates_utc=dates.isot.tolist(), covariance=cov.tolist(),
                elements=dict(zip(("a_au","e","i_deg","q_au","Q_au"),el)),
                floors_arcsec=dict(euclid=e_floor,decam=d_floor,hsc=hsc_floor,hsc_shared=.040)), physical


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel",type=Path,required=True)
    p.add_argument("--cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--astrometry",type=Path,required=True)
    p.add_argument("--decam",default="2023-12-31T01:33:00")
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    a.cache.mkdir(parents=True,exist_ok=True)
    with solar_system_ephemeris.set(str(a.kernel)):
        mainfit,state=run(a,.010,.05,.080)
        rng=np.random.default_rng(57413)
        draws=rng.multivariate_normal(mainfit["parameters"],mainfit["covariance"],size=384)
        states=np.array([mainfit["state"],*[state(d) for d in draws]])
        dates=Time([*[f"2019-10-02T{h:02d}:00:00" for h in range(4,17)],
                    *[f"2021-10-16T{h:02d}:00:00" for h in range(5,19)],
                    "2020-10-16T11:00:00"],scale="utc")
        tracks=propagate(states,mainfit["t0_tdb"],dates)
        variation={}
        for name, ef, df, hf, omit, dc, st in [
            ("large_floors",.025,.12,.14,-1,True,False),
            ("leave_decam_out",.010,.05,.08,-1,False,False),
            ("euclid_stacks",.0,.05,.08,-1,True,True),
            ("leave_first_hsc_out",.010,.05,.08,0,True,False),
            ("leave_second_hsc_out",.010,.05,.08,1,True,False),
            ("leave_third_hsc_out",.010,.05,.08,2,True,False),
        ]:
            r,_=run(a,ef,df,hf,omit,dc,st)
            r["predicted_radec_deg"]=propagate(r["state"],r["t0_tdb"],dates)[0].tolist()
            variation[name]=r
        e_draw=np.array([elements(s,mainfit["t0_tdb"]) for s in states[1:]])
    covsky=[]
    with (a.out/"linked_ephemeris.csv").open("w") as f:
        w=csv.writer(f)
        w.writerow(["utc","ra_deg","dec_deg","sigma_major_arcsec","sigma_minor_arcsec","angle_east_to_north_deg"])
        for date,xy in zip(dates,tracks.transpose(1,0,2)):
            scale=np.array([np.cos(np.deg2rad(xy[0,1]))*3600,3600])
            cv=np.cov((xy[1:]-xy[0]).T*scale[:,None])
            val,vec=np.linalg.eigh(cv)
            covsky.append(cv.tolist())
            w.writerow([date.isot,*xy[0],*np.sqrt(val[::-1]),np.rad2deg(np.arctan2(*vec[::-1,-1]))])
    out=dict(mainfit, alternatives=variation, ephemeris_dates=dates.isot.tolist(),
             predicted_radec_deg=tracks[0].tolist(), predicted_sky_covariance_arcsec2=covsky,
             element_standard_deviation=np.std(e_draw,axis=0).tolist())
    (a.out/"linked_orbit.json").write_text(json.dumps(out,indent=2)+"\n")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.4),layout="constrained")
    rr=np.array(mainfit["old_residual_en_arcsec"])
    ax.axhline(0,color="0.75",lw=1)
    ax.plot(rr[:,0],"o-",label="East")
    ax.plot(rr[:,1],"o-",label="North")
    ax.set(xticks=[0,1,2],xticklabels=
           [t[:10] for t in mainfit["hsc_dates_utc"]],ylabel="Calculated − observed (arcsec)",
           title="Subaru nightly astrometry")
    ax.legend()
    bx.scatter(e_draw[:,0],e_draw[:,1],s=8,alpha=.25)
    bx.set(xlabel="Heliocentric semimajor axis (AU)",ylabel="Eccentricity",
           title="Conditional astrometric draws")
    fig.savefig(a.out/"linked_orbit.png",dpi=160)
    print({k:v for k,v in mainfit.items() if k not in ("covariance","new_residual_en_arcsec")})


if __name__=="__main__":
    main()
