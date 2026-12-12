from scan import *
keys=set(rows)|set(json.load(open('results/control.json')))
json.dump({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(W.iterdir()) if f.name.split('.')[0] in keys and f.suffix!='.npz'},open('results/MANIFEST.json','w'),indent=1)
