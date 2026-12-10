"""Fit specified DES astrometry and predict other exposures without refitting them."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from astropy.time import Time

ROOT = Path(__file__).resolve().parents[1]
VALIDATION = ROOT.parent / 'validation'
sys.path.insert(0, str(VALIDATION / 'code'))
from frozen import KERNEL_SHA, SITE_FLOOR, digest, project


def read(path):
    return json.loads(path.read_text())


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')


def predictions(orbit, kernel, rows):
    positions = np.empty((len(rows),2))
    covariance = np.empty((len(rows),2,2))
    sites = np.array([r.get('site','decam') for r in rows])
    for site in set(sites):
        ix = np.flatnonzero(sites==site)
        times = Time([rows[k]['utc'] for k in ix], scale='utc')
        positions[ix],covariance[ix],_ = project(orbit, kernel, times, site, alternatives=False)
    return positions,covariance


def delta(pred, measured):
    scale = 3600 * np.array([np.cos(np.deg2rad(pred[1])), 1.])
    return (np.asarray(pred) - measured) * scale


def astrometry(file):
    kept = []
    for row in read(file)['measurements']:
        if not row['raw_astrometry'] or row['own_fit']['local_flux_snr'] <= 0:
            continue
        ra, dec = row['raw_astrometry']
        site = row.get('site','decam')
        sigma = np.hypot(.15 if site=='cfht' else .12, row['seeing'] / (2.355 * row['own_fit']['local_flux_snr']))
        kept.append(dict(site=site, utc=row['utc'], ra_deg=ra, dec_deg=dec,
                         sigma_arcsec=float(sigma), source=row['key'],
                         mag_ab_r_equiv=row['own_fit']['r_equiv']))
    return kept


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kernel', type=Path, required=True)
    p.add_argument('--train', type=Path, action='append', required=True)
    p.add_argument('--exclude-date', action='append', default=[])
    p.add_argument('--exclude-exposure', action='append', default=[])
    p.add_argument('--test', type=Path, nargs='+', required=True)
    p.add_argument('--jobs', type=Path, required=True)
    p.add_argument('--baseline', type=Path, default=ROOT/'results/frozen_orbit.json')
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    if digest(a.kernel) != KERNEL_SHA:
        raise ValueError('Unexpected DE440s kernel')
    a.out.mkdir(parents=True, exist_ok=True)
    input_astrometry = [row for f in a.train for row in astrometry(f)
                        if row['utc'][:10] not in a.exclude_date and row['source'] not in a.exclude_exposure]
    obs = read(VALIDATION / 'results/accepted_astrometry.json') + input_astrometry
    save(a.out / 'added.json', obs)
    subprocess.run([sys.executable, str(VALIDATION / 'code/refit.py'), '--kernel', str(a.kernel),
                    '--added', str(a.out / 'added.json'), '--out', str(a.out)], check=True)
    trials = read(a.out / 'refit_state_source.json')
    frozen = read(a.baseline)
    test = [row for f in a.test for row in astrometry(f)]
    for label, rows in [('training', input_astrometry), ('holdout', test)]:
        if not rows:
            continue
        before, oldcov = predictions(frozen, a.kernel, rows)
        after, newcov = predictions(trials, a.kernel, rows)
        comparisons = []
        for row, old, new, c0, c1 in zip(rows, before, after, oldcov, newcov):
            measured = [row['ra_deg'], row['dec_deg']]
            comparisons.append(dict(row, frozen_radec_deg=old.tolist(), trial_radec_deg=new.tolist(),
                  frozen_c_minus_o_arcsec=delta(old, measured).tolist(),
                  trial_c_minus_o_arcsec=delta(new, measured).tolist(),
                  frozen_covariance_en_arcsec2=c0.tolist(), trial_covariance_en_arcsec2=c1.tolist()))
        save(a.out / f'{label}.json', comparisons)
    work = read(a.jobs)
    all_positions = [j['image'] for j in work]
    before, _ = predictions(frozen, a.kernel, all_positions)
    after, c = predictions(trials, a.kernel, all_positions)
    plan = {}
    for j, old, new, cov in zip(work, before, after, c):
        row = j['image']
        year = row['utc'][:4]
        plan.setdefault(year, []).append(dict(exposure=j['key'], utc=row['utc'],
             band=row['ifilter'].split()[0], nominal_radec_deg=old.tolist(), trial_radec_deg=new.tolist(),
             trial_covariance_en_arcsec2=cov.tolist(),
             trial_3p44sigma_axes_arcsec=(3.44*np.sqrt(np.linalg.eigvalsh(cov)[::-1] + SITE_FLOOR**2)).tolist(),
             trial_offset_east_north_arcsec=delta(new, old).tolist(), geometric_pixel=True))
    for year, visits in plan.items():
        save(a.out / f'predict-{year}.json', dict(visits=visits))


if __name__ == '__main__':
    main()
