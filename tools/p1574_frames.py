"""Render illustrative cutouts from real FITS. See docs/P1-574-visuals.md."""
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates

from p1574_sky import engine

cache = Path(sys.argv[1])
dest = Path("site/img/p1574/frames")
dest.mkdir(exist_ok=True, parents=True)
study = Path("studies")
early = study / "2026-12-12-p1574-early-search"
cf = Path("archive/euclid-ees/subaru/des/results/cfht")
orbit, predict = engine(cache / "tengine", cache / "check04/de440s.bsp")
records = []
pilot = []
series = defaultdict(list)


def read(p):
    return json.loads(p.read_text())


def add(path, site, utc, band, group=None, shift=None, diag=None):
    records.append(dict(path=path, site=site, utc=utc, band=band, group=group,
                        shift=shift, diag=diag))


# Reuse the local Gaia registration at the field centre from the published tests.
for folder, log in [('check04', early/'results/measure04.txt'),
                    ('cfhtcheck', study/'2026-12-12-p1574-cfht2010-validation/results/log.txt')]:
    for key, xy in re.findall(r'^([0-9]+p) Gaia stars.*?shift .*?\[(.*?)\]', log.read_text(), re.M):
        if key == '1257744p':  # flagged edge
            continue
        path = cache/folder/(key+'.fits')
        hdr = fits.getheader(path)
        utc = Time(hdr['MJD-OBS']+hdr['EXPTIME']/172800, format='mjd').isot
        add(path, 'cfht', utc, hdr['FILTER'][0], shift=np.fromstring(xy, sep=' '))

for src in read(cf/'analysis-2017/calibration.json'):
    if src.get('source') in ('2184180p','2229134p'):
        add(cache/'tpixels'/(src['source']+'.fits'), 'cfht', src['utc'], 'gri',
            group='CFHT17', shift=src['wcs_catalog_shift_pix'])

for inst in ('cfht','decam'):
    for r in read(early/'config'/(inst+'.json')):
        key = r['id']
        day = r['utc'][:10]
        if day not in ['2003-09-25','2003-11-22','2006-08-20','2006-08-21','2012-10-20',
                       '2013-11-23','2014-09-19','2015-11-07']:
            continue
        if key == "c4d_121020_015051_ooi_g_ls11":  # rejected CCD
            continue
        reg = np.load(cache/'early574'/(key+'.diag.npz'))
        add(cache/'early574'/(key+'.fits'), inst, r['utc'], r['band'][0],
            diag=(reg['xy'], reg['J'], np.array(r['C']['xy'])))

for visit in [185602,185604,185608,185612,185616,185618]:
    path = cache/'warps19oct'/f'warp-{visit}.fits'
    add(path,'subaru',Time(fits.getheader(path)['DATE-AVG'],scale='tai').utc.isot,'r')

for visit, item in read(study/'2026-12-11-p1574-h200024/results/pixels.json')['visits'].items():
    add(cache/'warps19'/('warp-'+visit+'.fits'), 'subaru', item['expected']['utc'], 'g')

for night in read(study/'2026-12-12-p1574-subaru-photometry/results/forced_hsc.json').values():
    visits = sorted(night['visits'], key=lambda v: v['utc'])
    for i in np.rint(np.linspace(0,len(visits)-1,6)).astype(int):
        v = visits[i]
        add(cache/'tpixels'/(str(v['visit'])+'.fits'), 'subaru', v['utc'], 'r2')

for path in sorted((cache/'tpixels').glob('c4d*.fits')):
    y = path.name[4:6]
    if path.stem == "c4d_171012_023619":  # prediction falls off chip
        continue
    hdr = fits.getheader(path)
    band = hdr['FILTER'][0]
    if y == '23' and band == 'g':
        continue
    if y == '24' and band != 'r':
        continue
    day = Time(hdr['MJD-OBS']+hdr['EXPTIME']/172800, format='mjd').isot
    group = 'DES'+y if y in ('16','17','18') else ('D24' if y=='24' else None)
    if day.startswith('2025-01'):
        group = 'Jan25'
    add(path,'decam',day,band,group)


def offsets(radec, origin):
    return (radec-origin)*[3600*np.cos(np.radians(origin[1])), 3600]


def render(rec, center, width):
    path = rec['path']
    side = 192
    y, x = np.mgrid[:side,:side]
    en = (side/2 - .5 - np.stack((x,y),-1).reshape(-1,2))*width/side
    sky = center+en/[3600*np.cos(np.radians(center[1])),3600]
    with fits.open(path) as hdus:
        for h in hdus:
            if not h.shape or len(h.shape)!=2:
                continue
            w = WCS(h.header).celestial
            xy = w.all_world2pix([center],0)[0]
            if (xy<0).any() or (xy>=h.shape[::-1]).any():
                continue
            if rec['diag'] is not None:
                origin, J, q = rec['diag']
                pix = origin + offsets(sky,q) @ J
            else:
                pix = w.all_world2pix(sky,0)
                if rec['shift'] is not None:
                    pix += rec['shift']
            data = map_coordinates(h.data, pix.T[::-1], order=1, output=float,
                                   cval=np.nan).reshape(side,side)
            break
        else:
            raise ValueError(path)
    # Smooth only for display. Fixed angular kernel and robust local contrast.
    ok = np.isfinite(data)
    assert ok.mean() > .5, (path,ok.mean())
    data[~ok] = np.nanmedian(data)
    data = gaussian_filter(data, .22*side/width)
    data -= np.median(data)
    noise = np.median(abs(data))*1.4826
    assert noise > 0, path
    if rec["utc"].startswith("2023-12-31"):
        assert ok.all()
        pilot.append(data / noise)
    scaled = np.clip(195-46*np.arcsinh(data/noise),0,255).astype('uint8')
    img = Image.fromarray(scaled)
    img.putalpha(Image.fromarray(ok.astype('uint8')*255))
    img.save(dest/(path.stem+'.png'))
    return dict(id=path.stem, utc=rec['utc'], band=rec['band'], site=rec['site'],
                sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                prediction=rec['xy'].round(8).tolist(),
                marker=(.5-offsets(rec['xy'],center)/width).round(5).tolist())


for site in ('cfht','decam','subaru'):
    rows = [r for r in records if r['site']==site]
    xy = predict([r['utc'] for r in rows],site)
    for r, q in zip(rows,xy):
        r['xy'] = q
        series[r['group'] or r['utc'][:10]].append(r)

out = {}
for key, rows in series.items():
    rows.sort(key=lambda r:r['utc'])
    center = np.mean([r['xy'] for r in rows],axis=0)
    fixed = len(rows)>1 and rows[0]['utc'][:10]==rows[-1]['utc'][:10]
    width = 20 if fixed and np.max(abs(offsets([r['xy'] for r in rows],center)))>5 else 16
    frames = [render(r,center if fixed else r['xy'],width) for r in rows]
    print(key, len(rows), frames[0]['marker'],frames[-1]['marker'], flush=True)
    out[key] = dict(fixed=fixed,width=width,frames=frames)
Path('site/data/p1574_frames.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')

# Fixed sky over 23 minutes. Illustrative only, independent of pilot photometry.
assert len(pilot) == 8
stack = np.mean(pilot, axis=0)
stack -= np.median(stack)
sigma = 1.4826 * np.median(abs(stack))
Image.fromarray(np.clip(195-46*np.arcsinh(stack/sigma), 0, 255).astype('uint8')).save(
    dest.parent / "decam-pilot-stack.png")
