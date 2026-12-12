"""Fetch the 2016–2025 ground inputs listed in the published film manifest."""
import csv
import io
import json
import os
import sys
from pathlib import Path

import requests
from astropy.io import fits
from astropy.nddata import Cutout2D
from astropy.wcs import WCS


def read(path):
    return json.loads(Path(path).read_text())


def fetch(cache):
    dest = cache / 'tpixels'
    dest.mkdir(parents=True, exist_ok=True)
    ids = {f['id'] for group in read('site/data/p1574_frames.json').values()
           for f in group['frames'] if f['utc'] >= '2016'}

    def download(key, url, params=None, cutout=None):
        path = dest / (key + '.fits')
        if key not in ids or path.exists():
            return
        auth = None
        if cutout is not None:
            auth = os.environ['HSCLA_USERNAME'], os.environ['HSCLA_PASSWORD']
        r = requests.get(url, params=params, auth=auth, timeout=180)
        r.raise_for_status()
        if not r.content.startswith(b'SIMPLE'):
            raise ValueError(key)
        if cutout is None:
            path.write_bytes(r.content)
        else:
            with fits.open(io.BytesIO(r.content)) as hdus:
                w = WCS(hdus[1].header)
                c = Cutout2D(hdus[1].data, w.all_world2pix([cutout], 0)[0], (230, 230), wcs=w)
                fits.writeto(path, c.data, c.wcs.to_header(relax=True))

    def decam(key, md5, hdu):
        download(key, f'https://astroarchive.noirlab.edu/api/retrieve/{md5}/',
                 {'hdus': f'0,{hdu}'})

    study = Path('studies')
    photo = study / '2026-12-12-p1574-photometry/results'
    for kind in ['ref', 'des']:
        forced = read(photo / f'forced_{kind}.json')
        for target in read(photo / f'positions_{kind}.json')['targets']:
            key = target['exposure']
            if key in ids:
                ext = forced[key]['ccds'][0].get('ext')
                if ext:
                    hdu = next(c['hdu'] for c in target['ccds'] if c['ext'] == ext)
                    decam(key, target['md5'], hdu)
    for job in read('archive/euclid-ees/subaru/validation/results/decam/jobs.json'):
        if job['key'] in ids and job['key'].startswith('c4d_25'):
            decam(job['key'], job['image']['md5sum'], job['chips'][0]['hdu'])

    with open('brief/supplement/astrometry.csv') as f:
        for row in csv.DictReader(f):
            if row['utc'].startswith('2017'):
                key = row['exposure_id']
                download(key, 'https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync',
                         {'ID': f'cadc:CFHT/{key}.fits.fz',
                          'CIRCLE': f"{row['ra_deg']} {row['dec_deg']} 0.05"})

    hsc = study / '2026-12-12-p1574-subaru-photometry/results'
    base = read(hsc / 'hscla_index.json')['base']
    for night, group in read(hsc / 'forced_hsc.json').items():
        for v in group['visits']:
            name = f"CORR-{v['visit']:07d}-{v['ccd']}.fits"
            download(str(v['visit']), f'{base}/{night}/HSC-R2/corr/{name}', cutout=v['radec_deg'])

    h19 = study / '2026-12-11-p1574-h200024'
    sys.path.insert(0, str(h19 / 'code'))
    import h200024 as h
    e = read(h19 / 'results/pixels.json')['visits']['190336']['expected']
    for folder, service, ra, dec, band, rerun, prefix in [
        ('warps19', h.PDR3, e['ra'], e['dec'], 'HSC-G', 'pdr3_wide', 'HSCSSP'),
        ('warps19oct', h.HSCLA, 9.007314, 4.298004, 'HSC-R', 'la2020', 'HSCLA'),
    ]:
        if os.environ.get(prefix + '_USERNAME'):
            h.AUTH = os.environ[prefix + '_USERNAME'], os.environ[prefix + '_PASSWORD']
        h.fetch_warps(service, ra, dec, band, rerun, cache / folder, semi=28)
    missing = ids - {p.stem for d in (dest, cache/'warps19', cache/'warps19oct')
                     for p in d.glob('*.fits')}
    if missing:
        raise ValueError(sorted(missing))


if __name__ == '__main__':
    fetch(Path(sys.argv[1]))
