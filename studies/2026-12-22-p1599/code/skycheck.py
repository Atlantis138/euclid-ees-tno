from identity import *

if __name__ == "__main__":
    obs = load(O / "photT+0.json")[69]["psf"]
    jobs = [
        ("October" + str(i), dict(mjd=r["mjd"], psf=dict(radec=r["pos"])), engine)
        for i, r in enumerate(obs[:2])
        for engine in ["sky", "jpl"]
    ]
    vals = []
    for item in Pool(2).map(query, jobs):
        vals.append(item)
        dump(O / "october_id.json", vals)
