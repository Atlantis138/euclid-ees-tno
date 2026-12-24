"""Audit inputs and reported time windows. No network and no comparison photometry."""
from pathlib import Path
import csv,hashlib,re
from datetime import datetime
from collections import Counter
root=Path(__file__).resolve().parents[1]
def load(f):
    with open(root/f) as fp:return list(csv.DictReader(fp))
def audit():
    if not __debug__:raise RuntimeError('Assertions must be enabled.')
    manifest=root/'SHA256SUMS'
    if manifest.exists():
        for line in manifest.read_text().splitlines():
            digest,f=line.split('  ',1)
            assert hashlib.sha256((root/f).read_bytes()).hexdigest()==digest,f
    ts=load('data/targets.csv');ps=load('data/positions.csv');ws=load('data/plan.csv')
    assert len({r['target'] for r in ts})==len({r['trkSub'] for r in ts})==len(ts)==532
    assert Counter(r['role'] for r in ts)==dict(PRIMARY=428,EXTENSION=101,CASE=1,PILOT=2)
    assert Counter(r['batch'] for r in ps)==dict(A=6414,B=966)
    assert len({(r['target'],r['visit']) for r in ps})==2851
    assert Counter(r['batch'] for r in ws)==dict(A=7486,B=1843)
    assert len({(r['target'],r['vis_file']) for r in ws})==len(ws)
    assert len({r['vis_file'] for r in ws})==593
    assert len({r['visit'] for r in ws})==149
    assert {r['target'] for r in ws}=={r['target'] for r in ts}
    key={r['id']:r for r in ps}
    expanded={(r['id'],d) for r in ps for d in r['dithers']}
    assert {(r['pos_id'],r['dither']) for r in ws if r['pos_id']}==expanded
    for r in ws:
        assert re.fullmatch('EUC_VIS_SWL-DET-0'+r['visit']+'-0'+str(int(r['dither'])-1)+r'-1-0000000__\d{8}T\d{6}\.\d+Z\.fits',r['vis_file'])
        if r['origin']=='single':
            obs=key[r['pos_id']]
            mjd=datetime.fromisoformat(obs['utc'].replace('Z','+00:00')).timestamp()/86400+40587
            assert abs(float(r['mid_mjd_utc'])-mjd)*86400<0.002
    assert [r['trkSub'] for r in ts if r['target']=='P1-417']==['ELP00BV']
    geo=load('checks/P1-417_geometry.csv')
    assert len(geo)==17 and sum(float(r['edge_px'])>=0 for r in geo)==16
    print('PASS. 532 targets, 7380 positions, 2851 object-visits,',len(expanded),'reported components,',len(ws),'geometric requests.')
if __name__=='__main__':audit()
