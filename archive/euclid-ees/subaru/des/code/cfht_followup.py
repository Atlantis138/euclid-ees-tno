"""Re-query CFHT footprints using the DES-extended orbit before obtaining more pixels."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from astropy.time import Time
import numpy as np
import requests

from holdout import KERNEL_SHA, SITE_FLOOR, digest, project, read, save
from archive import cadc_sweep, predicted


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kernel', type=Path, required=True)
    p.add_argument('--orbit', type=Path, required=True)
    p.add_argument('--years', nargs='+', type=int, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    if digest(a.kernel) != KERNEL_SHA:
        raise ValueError('Unexpected DE440s kernel')
    orbit = read(a.orbit)
    t0,t1 = Time([f'{min(a.years)}-01-01', f'{max(a.years)+1}-01-01'],scale='utc').mjd
    times = Time(np.arange(t0,t1+5,5),format='mjd',scale='utc')
    sky,cov,_ = project(orbit,a.kernel,times,'cfht',alternatives=False)
    major = 3.44*np.sqrt(np.linalg.eigvalsh(cov)[:,-1]+SITE_FLOOR**2)
    eph = [dict(site='cfht',utc=t,ra_deg=float(ra),dec_deg=float(dec),
                operational_major_arcsec=float(rad),max_alternate_offset_arcsec=0.)
           for t,(ra,dec),rad in zip(times.isot,sky,major)]
    a.out.mkdir(parents=True,exist_ok=True)

    def query(year):
        try:
            result = cadc_sweep(eph,'MegaPrime','cfht',f'{year}-01-01',f'{year+1}-01-01')
        except requests.RequestException as error:
            result = dict(error=type(error).__name__)
        print(year,result.get('http'),len(result.get('rows',[])),result.get('error',''),flush=True)
        return dict(year=year,**result)

    with ThreadPoolExecutor(3) as pool:
        responses = list(pool.map(query,a.years))
    rows = [r for result in responses for r in result.get('rows',[])]
    matches = predicted('cfht',rows,orbit,a.kernel)
    save(a.out/'cfht-exact-exposures.json',matches)
    save(a.out/'cfht-exact-queries.json',[dict({k:v for k,v in r.items() if k!='rows'},
         returned_rows=len(r.get('rows',[]))) for r in responses])
    print('Exact candidate exposures',len(matches),flush=True)


if __name__ == '__main__':
    main()
