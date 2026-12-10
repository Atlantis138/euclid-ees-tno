"""Test the DES-extended orbit at fixed positions in previously fetched archives."""
import argparse
from collections import defaultdict
from pathlib import Path

from astropy.time import Time
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from holdout import KERNEL_SHA, SITE_FLOOR, digest, project, read, save
from scan import exposures, prepare, score, sigma, REFERENCE_MAG


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kernel', type=Path, required=True)
    p.add_argument('--orbit', type=Path, required=True)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--catalog', type=Path, required=True)
    p.add_argument('--site', choices=('decam','cfht','subaru'), required=True)
    p.add_argument('--predictions', type=Path)
    p.add_argument('--years', nargs='+', required=True)
    p.add_argument('--bands', nargs='+', default=('r','i'))
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    if digest(a.kernel) != KERNEL_SHA:
        raise ValueError('Unexpected DE440s kernel')
    a.out.parent.mkdir(parents=True,exist_ok=True)
    inputs = [(f,r) for f,r in exposures(a.site,a.predictions,a.work)
              if r['utc'][:4] in a.years and r['band'] in a.bands]
    if not inputs:
        p.error('no science files')
    catalog = np.load(a.catalog)
    unique = {row['source']: row for _,row in inputs}
    times = Time([r['utc'] for r in unique.values()],scale='utc')
    sel, cov, _ = project(read(a.orbit),a.kernel,times,a.site,alternatives=False)
    forecast = {k: (xy,c) for k,xy,c in zip(unique,sel,cov)}
    grouped = defaultdict(list)
    for path,r in inputs:
        xy,c = forecast[r['source']]
        ops = 3.44 * np.sqrt(np.linalg.eigvalsh(c)[::-1] + SITE_FLOOR**2)
        updated = dict(r,ra_deg=float(xy[0]),dec_deg=float(xy[1]),
                       operational_major_arcsec=float(ops[0]),operational_minor_arcsec=float(ops[1]),
                       sky_cov_arcsec2=c.tolist())
        # Recalibrate the catalog exclusion masks in the new tangent plane.
        grouped[r['utc'][:4]].append((path,updated))
    result = {}
    calibration = []
    for year, items in sorted(grouped.items()):
        shifted, records = prepare(items,catalog)
        calibration.extend(records)
        if not shifted:
            continue
        stats = score(shifted,np.zeros((1,2)))
        by_visit = []
        for key,(row,z,model,pixels) in stats['per_visit'].items():
            by_visit.append(dict(exposure=key,utc=row['utc'],band=row['band'],
                     position=[row['ra_deg'],row['dec_deg']],
                     ellipse_arcsec=[row['operational_major_arcsec'],row['operational_minor_arcsec']],
                     usable=bool(pixels[0] and np.isfinite(z[0])),
                     raw_matched_snr=float(z[0]) if np.isfinite(z[0]) else None,
                     model_snr_r2436=float(model[0]) if np.isfinite(model[0]) else None))
        expected = float(stats['model_snr'][0][0])
        # Use the same small sky translation on every exposure, preserving the motion.
        step = np.arange(-18.,18.1,.6)
        dx,dy = np.meshgrid(step,step)
        xy = np.c_[dx.ravel(),dy.ravel()]
        translated = []
        eye = np.eye(2).tolist()
        for frame in shifted:
            row,*data = frame
            translated.append((dict(row,sky_cov_arcsec2=eye),*data))
        # For isotropic covariance, offsets() assigns the major axis north and the other west.
        controls = score(translated,xy[:,[1,0]]*[1.,-1.]/np.hypot(1.,SITE_FLOOR))
        usable = (np.hypot(*xy.T)>=3.) & (controls['count'][0]>=stats['count'][0][0])
        use = controls['z'][0][usable]
        median = float(np.median(use)) if len(use) else 0.
        scale = max(1.,sigma(use)) if len(use) else 1.
        if expected>0 and a.site=='decam':
            f, ax = plt.subplots(figsize=(5.8,4.9),layout='constrained')
            z = (controls['z'][0]-median)/scale
            image = ax.pcolormesh(dx,dy,np.where(controls['count'][0]>0,z,np.nan).reshape(dx.shape),
                                  shading='nearest',vmin=-5,vmax=5,cmap='RdBu_r')
            f.colorbar(image,ax=ax,label='S/N, empirical scale')
            ax.plot(0,0,'k+',ms=10)
            ax.set(xlabel='East translation (arcsec)',ylabel='North translation (arcsec)',
                   title=f'{year} DECam · forced orbital positions',aspect='equal')
            f.savefig(a.out.with_name(f'{a.out.stem}-{year}.png'),dpi=150)
            plt.close(f)
        result[year] = dict(joint_raw_matched_snr=float(stats['z'][0][0]),
             joint_empirical_snr=float((stats['z'][0][0]-median)/scale) if expected>0 else None,
             translated_controls=dict(count=len(use),center=median,scale=scale,
                  at_least_as_high=int((use>=stats['z'][0][0]).sum()) if expected>0 else None,
                  maximum=float(use.max()) if len(use) else None),
             expected_snr_r2436=expected,
             nominal_5sigma_r_equiv=float(REFERENCE_MAG+2.5*np.log10(expected/5)) if expected>0 else None,
             nights=stats['night_names'],night_snr=stats['night_z'][:,0].tolist(),
             night_count=stats['night_count'][:,0].tolist(),visits=by_visit)
    save(a.out,dict(site=a.site,science_crops=len(inputs),fixed_coordinate_results=result,
                    calibration=calibration))


if __name__ == '__main__':
    main()
