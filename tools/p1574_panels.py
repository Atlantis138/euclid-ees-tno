"""Fixed-prediction display stacks. Run with the FITS cache from P1-574-visuals.md."""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates

cache = Path(sys.argv[1])
groups = json.loads(Path('site/data/p1574_frames.json').read_text())
dest = Path('site/img/p1574')
size = 160
grid = (size/2-.5-np.indices((size,size))[::-1].reshape(2,-1).T)*10/size


def stamp(frame, center):
    folder = 'warps19' if frame['site']=='subaru' else 'tpixels'
    with fits.open(cache/folder/(frame['id']+'.fits')) as hdus:
        for h in hdus:
            if not h.shape or len(h.shape)!=2:
                continue
            w = WCS(h.header).celestial
            sky = center+grid/[3600*np.cos(np.deg2rad(center[1])),3600]
            pix = w.all_world2pix(sky,0)
            data = map_coordinates(h.data,pix.T[::-1],order=1,output=float,
                                   cval=np.nan).reshape(size,size)
            if np.isfinite(data).all():
                data = gaussian_filter(data, .22*size/10)
                data -= np.median(data)
                return data/np.median(abs(data))
    raise ValueError(frame)


def save(name, frames, fixed=False):
    mid = np.mean([f['prediction'] for f in frames],axis=0)
    a = np.mean([stamp(f,mid if fixed else f['prediction']) for f in frames],axis=0)
    a -= np.median(a)
    sigma = 1.4826*np.median(abs(a))
    im = np.clip(195-48*np.arcsinh(a/sigma),0,255).astype('uint8')
    Image.fromarray(im).save(dest/('proof-'+name+'.png'))


h = groups['2019-11-01']['frames']
save('sky',h,True)
save('motion',h)
save('odd',h[::2])
save('even',h[1::2])
for group, days in [('DES16',['09-10','11-18']),('DES18',['10-18'])]:
    frames = groups[group]['frames']
    for day in days:
        save(day,[f for f in frames if f['utc'][5:10]==day])
