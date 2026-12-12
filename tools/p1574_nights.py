"""Compile the bilingual observing log. Run from the repository root."""
import csv
import json
import re
from pathlib import Path

study = Path('studies')
early = study / '2026-12-12-p1574-early-search/config'
photo = study / '2026-12-12-p1574-photometry'
validation = Path('archive/euclid-ees/subaru/validation/results')
rows = {}


def read(path):
    return Path(path).read_text()


def load(path):
    return json.loads(read(path))


def add(day, camera, anchor, status, reason, band='', xy=None):
    row = rows.setdefault((day, camera), dict(day=day, camera=camera, bands=[], mag=[]))
    row.update(anchor=anchor, status=status, reason=reason.split('|'))
    if band and band not in row['bands']:
        row['bands'].append(band)
    if xy is not None:
        row.setdefault('prediction', xy)
    return row


for season in load(validation/'cfht/halo/imaging.json').values():
    for d in season['exposure_dates']:
        key, note = {
            '2015': ('des2013', '窗口边缘为主|Mostly edge coverage'),
            '2016': ('des2016', '单帧主导季节峰|Season peak dominated by one frame'),
            '2017': ('cfht2017', '季节检验未获可靠测位|No secure seasonal position')
        }[d[:4]]
        add(d, 'CFHT', key, 'limited', note)

for camera in ['CFHT', 'DECam']:
    for x in sorted(load(early/(camera.lower()+'.json')), key=lambda x: x['utc']):
        d = x['utc'][:10]
        y = d[:4]
        reason = {
            '2003': '背景残差|Background residuals',
            '2006': '异常像素|Defective pixel',
            '2010': '单晚运动证据不足|Weak motion constraint',
            '2012': '季节对照未通过|Season controls failed',
            '2013': '季节信号弱|Weak seasonal signal',
            '2014': '时间跨度仅 3 分钟|Only 3 min' if camera == 'CFHT' else '单帧信号弱|Weak single exposure',
            '2015': '扣背景后减弱|Weaker after subtraction'
        }[y]
        reason = {'2003-09-27': '边缘噪声|Edge noise', '2006-08-19': '校准后脱靶|Outside calibrated footprint',
                  '2006-08-21': '边缘噪声|Edge noise'}.get(d, reason)
        add(d, camera, 'cfht'+y if y <= '2010' else 'des2013',
            'lead' if y == '2010' else 'limited', reason, x['band'][0], x['B']['xy'])

for x in load(validation/'decam/jobs.json'):
    d = x['date_obs'][:10]
    reason = '季节残差延展|Extended seasonal residual' if d[:4]=='2024' else '深度不足|Too shallow'
    if not x['chips'] and (d, 'DECam') not in rows:
        reason = '无可用芯片|No usable CCD'
    elif not x['chips']:
        continue
    add(d, 'DECam', 'decam'+d[:4], 'limited', reason, x['filter'][0])

for kind in ['des','ref']:
    for x in load(photo/f'results/positions_{kind}.json')['targets']:
        d = x['utc'][:10]
        camera = 'DES' if kind == 'des' else 'DECam'
        key = {'2016':'des2016','2017':'cfht2017','2018':'des2018','2023':'survey',
               '2024':'decam2024','2025':'decam2025'}[d[:4]]
        reason = {'2016-12-05':'芯片间隙|Chip gap','2017-10-12':'像素掩膜|Masked',
                  '2018-09-09':'邻近星系|Extended neighbour','2016-11-24':'邻近背景源|Nearby source'}.get(
                      d,'仅强制测光|Forced photometry only')
        if d[:4]=='2024':
            reason='季节残差延展|Extended seasonal residual'
        if d[:4]=='2025':
            reason='深度不足|Too shallow'
        add(d,camera,key,'limited',reason,x['band'],x['radec_deg'])

# Show the reported forced fluxes only at S/N >= 3, never as new detections.
for line in read(photo/'REPORT.md').splitlines():
    if line.startswith('| c4d_'):
        exp, band, flux, sn, mag, neighbour = map(str.strip,line.split('|')[1:7])
        d = '20'+exp[4:6]+'-'+exp[6:8]+'-'+exp[8:10]
        if sn != '—' and float(sn)>=3 and not neighbour:
            rows[d,'DES']['mag'].append(band+' '+mag)

for group in load('site/data/p1574_frames.json').values():
    for f in group['frames']:
        d = f['utc'][:10]
        if d.startswith('2004'):
            add(d,'CFHT','cfht2004','lead','联合对照未通过|Joint controls failed',f['band'],f['prediction'])
        if d=='2019-10-02':
            add(d,'HSC','hsc2019','limited','背景残差|Background residuals','r',f['prediction'])

add('2021','HSC','subaru2021','gap','未取得影像|Images unavailable')
for d,band,limit in re.findall(r'^\| (2025-07-\d+) .*?\| (\w) \| ([\d.]+)',read(study/'2026-12-11-p1574-rubin-check/REPORT.md'),re.M):
    r=add(d,'Rubin','decam2025','limited','深度不足|Too shallow',band)
    r['depth']=max(float(limit),r.get('depth',0))

with open('brief/supplement/astrometry.csv') as src:
    for x in csv.DictReader(src):
        d=x['utc'][:10]
        y=d[:4]
        if y=='2004':
            continue
        camera,key,band,mag,note={
            '2016':('DES','des2016','','','测位|Astrometry'),
            '2017':('CFHT','cfht2017','gri','','两夜联合检出|Two-night detection'),
            '2018':('DES','des2018','','','跨季测位|Cross-season link'),
            '2019':('HSC','hsc2019','g','g 25.0–25.4','H200024'),
            '2020':('HSC','subaru2020','r2','r* '+dict(zip(['14','15','16','17'],['24.05','24.40','24.11','24.06'])).get(d[-2:],''),'联合测位|Joint astrometry'),
            '2023':('VIS','euclid','VIS','VIS '+('24.10–24.24' if d.endswith('30') else '24.22–24.37'),'短弧|Short arc')
        }[y]
        if 'DECam' in x['instrument'] and y=='2023':
            camera,key,band,mag,note='DECam','survey','','r* 24.36','视差叠加|Parallax stack'
        r=add(d,camera,key,'lead' if y=='2017' else 'used',note,band)
        if mag:
            r['mag']=[mag]
        r.setdefault('measured',[float(x['ra_deg']),float(x['dec_deg'])])
        r['positions']=r.get('positions',0)+1

# Only list the frames actually illustrated. These can be a subset of a night.
for group in load('site/data/p1574_frames.json').values():
    for f in group['frames']:
        d = f['utc'][:10]
        camera = {'subaru':'HSC','cfht':'CFHT','decam':'DES' if '2016'<=d[:4]<='2018' else 'DECam'}[f['site']]
        r = rows[d,camera]
        r.setdefault('prediction',f['prediction'])
        r.setdefault('frames',[]).append([f['utc'][11:19],f['band'],f['id']])
with open('brief/supplement/observation_index.csv') as src:
    for x in csv.DictReader(src):
        if x['facility']=='Euclid VIS':
            rows[x['epoch'][:10],'VIS'].setdefault('frames',[]).append(
                [x['epoch'][11:19],'VIS',x['identifier']])
assert sum(len(r.get('frames',[])) for r in rows.values())==116
assert sum(r.get('positions',0) for r in rows.values() if r['status']=='used')==25
assert rows['2023-12-31','DECam']['positions']==1
Path('site/data/p1574_nights.json').write_text(json.dumps(
    [rows[k] for k in sorted(rows,reverse=True)],ensure_ascii=False,indent=1)+'\n')
