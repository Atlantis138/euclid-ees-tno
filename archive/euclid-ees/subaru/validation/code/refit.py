"""Re-fit only approved held-out astrometry; preserve residuals from the frozen fit."""
import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np
from astropy.coordinates import solar_system_ephemeris
from astropy.time import Time
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import least_squares

from frozen import HERE, SITES, project
from orbit import model, prepare_dynamics, propagate, topocenter
sys.path.insert(0,str(HERE.parent/"code"))
from link import elements, RV_SCALE


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kernel",type=Path,required=True)
    p.add_argument("--added",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    e=json.loads((HERE/"results/frozen_orbit.json").read_text())
    a.out.mkdir(parents=True,exist_ok=True)
    added=json.loads(a.added.read_text())
    old=[dict(r,site="subaru",sigma_arcsec=.08,source="2020 Subaru baseline") for r in
         csv.DictReader((HERE.parent/"results/subaru_astrometry.csv").open()) if r["peak"]=="1"]
    total=old+added
    times=Time([r["utc"] for r in total],scale="utc")
    sky=np.array([[float(r[k]) for k in ("ra_deg","dec_deg")] for r in total])
    scale=np.c_[np.cos(np.deg2rad(sky[:,1]))*3600,np.full(len(sky),3600)]
    sigma=np.array([r["sigma_arcsec"] for r in total])
    sites=np.array([r["site"] for r in total])
    chips=(sites[:,None]==sites)&(sites[:,None]=="subaru")
    extra=np.diag(sigma**2)+chips*.04**2
    before=[]
    for site in set(sites):
        ix=np.flatnonzero(sites==site)
        pred,cv,_=project(e,a.kernel,times[ix],site,alternatives=False)
        for k,q,c in zip(ix,pred,cv):
            before.append(dict(index=int(k),frozen_prediction=q.tolist(),covariance_en_arcsec2=c.tolist(),
                               calculated_minus_measured_en_arcsec=((q-sky[k])*scale[k]).tolist()))
    before.sort(key=lambda r:r["index"])
    with solar_system_ephemeris.set(str(a.kernel)):
        state, modern, ym, vc, meta, _, _=model("P1-574",False,"2023-12-31T01:33:00",
                          HERE.parent/"results/horizons",return_problem=True)
        t0=meta["t0_tdb"]
        search_times=Time(np.r_[times.tdb.jd,t0-1.1,t0+1.1],format="jd",scale="tdb")
        end,start,mass,spl,_=prepare_dynamics(t0,search_times)
        eyes=np.zeros((len(times),3))
        for site in set(sites):
            ix=sites==site
            eyes[ix]=topocenter(times[ix],SITES[site])
        dyn=end,start,mass,spl,eyes
        now_l=cholesky(vc,lower=True)
        ext_l=cholesky(extra,lower=True)

        def physical(p):
            return np.concatenate(state(p[:5],p[5]*RV_SCALE))

        def ext(p):
            return (propagate(physical(p),t0,times,dynamics=dyn)[0]-sky)*scale

        def residual(p):
            new=solve_triangular(now_l,modern(p[:5],p[5]*RV_SCALE)-ym,lower=True)
            archival=solve_triangular(ext_l,ext(p),lower=True)
            return np.r_[new.ravel(),archival.ravel()]

        def jac(p):
            inc=np.diag([2e-4,2e-4,2e-5,2e-5,1e-4,2e-5])
            return np.column_stack([(residual(p+h)-residual(p-h))/(2*h.max()) for h in inc])
        out=least_squares(residual,e["fit_parameters"],jac=jac,x_scale="jac",xtol=5e-9,ftol=5e-9)
        cov=np.linalg.inv(out.jac.T@out.jac)
        evec=np.vstack([out.x,out.x+np.linalg.cholesky(cov).T,out.x-np.linalg.cholesky(cov).T])
        estimate=np.array([physical(s) for s in evec])
        el=elements(estimate[0],t0)
        draw=np.array([elements(s,t0) for s in estimate[1:]])
        uncertainty=np.linalg.norm((draw[:6]-draw[6:])/2,axis=0)
        pref=dict(e,t0_tdb=t0,state=estimate[0].tolist(),symmetric_states=estimate.tolist(),
                  alternatives={},fit_parameters=out.x.tolist(),fit_covariance=cov.tolist())
        ra=ext(out.x)
    result=dict(frozen_reference=e["source_commit"],fit_parameters=out.x.tolist(),fit_covariance=cov.tolist(),
                state=estimate[0].tolist(),chi2=float(out.fun@out.fun),dof=len(out.fun)-6,
                elements=dict(zip(("a_au","e","i_deg","q_au","Q_au"),el)),
                element_linear_sigma=dict(zip(("a_au","e","i_deg","q_au","Q_au"),uncertainty)),
                observations=[dict(r,**b,refit_calculated_minus_measured_en_arcsec=s.tolist())
                              for r,b,s in zip(total,before,ra)])
    (a.out/"refit.json").write_text(json.dumps(result,indent=2)+"\n")
    (a.out/"refit_state_source.json").write_text(json.dumps(pref,indent=2)+"\n")
    print(json.dumps({k:result[k] for k in ("elements","element_linear_sigma","chi2","dof")}))
    for r in result["observations"][len(old):]:
        print("Holdout",r["site"],r["utc"],r["calculated_minus_measured_en_arcsec"])


if __name__=="__main__":
    main()
