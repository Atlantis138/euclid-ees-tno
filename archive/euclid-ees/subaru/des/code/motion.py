"""Compare intra-night CFHT centroid motion against the held-out orbit."""
import argparse
from pathlib import Path

from astropy.time import Time
import numpy as np

from holdout import astrometry, predictions, read, save


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kernel', type=Path, required=True)
    p.add_argument('--orbit', type=Path, required=True)
    p.add_argument('--measurements', type=Path, required=True)
    p.add_argument('--night', required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    rows = sorted([r for r in astrometry(a.measurements) if r['utc'].startswith(a.night)],key=lambda r:r['utc'])
    if len(rows)<2:
        p.error('at least two measurements of the night are required')
    t = Time([r['utc'] for r in rows],scale='utc')
    hours = (t-t[0]).to_value('hour')
    sigma = np.asarray([r['sigma_arcsec'] for r in rows])
    design = np.c_[np.ones(len(hours)),hours]/sigma[:,None]
    measured = np.asarray([[r['ra_deg'],r['dec_deg']] for r in rows])
    model,_ = predictions(read(a.orbit),a.kernel,rows)
    scale = 3600*np.array([np.cos(np.deg2rad(model[0,1])),1.])
    vectors = {}
    for label,xy in [('observed',measured),('predicted',model)]:
        p0 = (xy-model[0])*scale
        coeff = np.linalg.lstsq(design,p0/sigma[:,None],rcond=None)[0]
        vectors[label+'_arcsec_per_hour'] = coeff[1].tolist()
    cov = np.linalg.inv(design.T@design)
    save(a.out,dict(utc_night=a.night,elapsed_hours=float(hours[-1]),
                    sources=[r['source'] for r in rows],velocity_sigma_arcsec_per_hour=float(np.sqrt(cov[1,1])),
                    **vectors))


if __name__ == '__main__':
    main()
