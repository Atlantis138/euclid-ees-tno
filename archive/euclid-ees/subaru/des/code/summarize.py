"""Export the DES observation ledger and cross-season astrometry figure."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


def read(path):
    return json.loads(path.read_text())


def ledger(work, out):
    downloads = {}
    for file in sorted(work.glob('downloads_*.json')):
        for row in read(file):
            key = row['key'], row['ccd']
            if key not in downloads or 'file' in row:
                downloads[key] = row
    rows = []
    for job in read(work / 'jobs.json'):
        im = job['image']
        band = im['ifilter'].split()[0]
        for chip in job['chips']:
            key = job['key'], chip['ccd']
            record = downloads.get(key, {})
            rows.append(dict(utc_midpoint=im['utc'], exposure=job['key'], band=band,
                 ccd=chip['ccd'], science_product=Path(im['archive_filename']).name, science_md5=im['md5sum'],
                 dqmask_md5=job['mask']['md5sum'] if job['mask'] else None,
                 frozen_ra_deg=im['ra_deg'], frozen_dec_deg=im['dec_deg'],
                 frozen_major_arcsec=im['operational_major_arcsec'],
                 frozen_minor_arcsec=im['operational_minor_arcsec'],
                 status='science crop' if 'file' in record else record.get('error','not downloaded'),
                 crop_sha256=record.get('sha256')))
    with (out / 'observations.csv').open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def plot(work, out):
    series = [('2016', read(work / 'fit-2018/holdout.json'), '#586ca0'),
              ('2018', read(work / 'fit-2016/holdout.json'), '#a15433')]
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.45), layout='constrained')
    for ax, key, title in zip(
        axes, ('frozen_c_minus_o_arcsec','trial_c_minus_o_arcsec'),
        ('Original 2020–2023 orbit', 'Fit including the other DES season')):
        labels, num = [], 0
        for year, rows, color in series:
            for r in rows:
                east, north = r[key]
                sig = r['sigma_arcsec']
                keep = r['source'] in {'c4d_160910_075017','c4d_160910_075216',
                                       'c4d_161118_023626','c4d_181018_043536'}
                ax.errorbar(num, east, yerr=sig, fmt='o', ms=6, color=color,
                            markerfacecolor=color if keep else 'white', lw=1)
                ax.errorbar(num, north, yerr=sig, fmt='s', ms=5, color=color, alpha=.65,
                            markerfacecolor=color if keep else 'white', lw=1)
                labels.append(r['utc'][2:10] + (' i' if r['source'] in {
                    'c4d_160910_075216','c4d_161118_023626','c4d_180909_075025','c4d_181018_043536'} else ' r'))
                num += 1
        ax.set(xticks=np.arange(len(labels)), xticklabels=labels,
               ylabel='C−O (arcsec)', title=title)
        ax.tick_params(axis='x', labelrotation=52)
        ax.axhline(0, color='.45', lw=.8)
        ax.grid(axis='y', alpha=.25)
    fig.suptitle('DES cross-season tests · circles east, squares north · filled points retained')
    fig.savefig(out / 'cross-season.png', dpi=156)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    ledger(a.work,a.out)
    plot(a.work,a.out)


if __name__ == '__main__':
    main()
