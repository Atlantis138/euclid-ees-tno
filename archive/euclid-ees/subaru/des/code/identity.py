"""Query topocentric known-object services at DECam and CFHT candidate positions."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

from astropy.coordinates import SkyCoord
from astropy.time import Time
import requests


def lookup(url, params, json_body=False):
    try:
        resp = requests.get(url, params=params, timeout=(12, 70))
        try:
            result = resp.json() if json_body else resp.text
        except ValueError:
            result = resp.text
        return dict(params=params, http=resp.status_code, result=result)
    except requests.RequestException as error:
        return dict(params=params, error=type(error).__name__)


def skybot(row):
    ra, dec = row['raw_astrometry']
    q = {'-ep': float(Time(row['utc'], scale='utc').jd), '-ra': ra, '-dec': dec,
         '-rd': .05, '-mime': 'text', '-output': 'all', '-loc': '568' if row.get('site')=='cfht' else 'W84',
         '-filter': '0', '-objFilter': '111', '-from': 'Euclid-EES-DES'}
    return lookup('https://ssp.imcce.fr/webservices/skybot/api/conesearch.php', q)


def jpl(row):
    sky = SkyCoord(*row['raw_astrometry'], unit='deg')
    q = {'mpc-code': '568' if row.get('site')=='cfht' else 'W84', 'obs-time': row['utc'].split('.')[0],
         'fov-ra-center': sky.ra.to_string(unit='hourangle', sep='-', precision=2, pad=True),
         'fov-dec-center': sky.dec.to_string(unit='deg', sep='-', precision=1, pad=True),
         'fov-ra-hwidth': .05, 'fov-dec-hwidth': .05, 'two-pass': 'true',
         'suppress-first-pass': 'true', 'mag-required': 'false', 'req-elem': 'false', 'vmag-lim': 27}
    return lookup('https://ssd-api.jpl.nasa.gov/sb_ident.api', q, json_body=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--measurements', type=Path, nargs='+', required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--skybot-only', action='store_true')
    a = p.parse_args()
    astrometry = [r for file in a.measurements for r in json.loads(file.read_text())['measurements']
                  if r['raw_astrometry']]
    with ThreadPoolExecutor(5) as pool:
        cones = list(pool.map(skybot, astrometry))
    nights = {}
    for row in astrometry:
        nights.setdefault(row['utc'][:10], row)
    rectangles = {} if a.skybot_only else {row['key']: jpl(row) for row in nights.values()}
    out = [dict(key=row['key'], utc=row['utc'], radec_deg=row['raw_astrometry'],
                skybot=cone, jpl=rectangles.get(row['key'])) for row, cone in zip(astrometry, cones)]
    a.out.write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main()
