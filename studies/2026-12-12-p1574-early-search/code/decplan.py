from plan import *
items=[]
for row in read(res/'chips.json'):
    for c in row.get('chips',[]):
        if c['edge_distance_arcsec']<=0:
            items.append(dict(id=row['id'].split('.fits')[0],band=row['band'],mjd=row['mjd'],utc=Time(row['mjd'],format='mjd').isot,md5=row['md5'],exp=row['exp'],chip=c))
save(Path('config/decam.json'),plan(items,'decam'))
