from pathlib import Path
from astropy.io import fits
import collections, csv

with open("results/hsc.csv", "w") as file:
    w = csv.writer(file)
    w.writerow("tile visit TAI exptime proposal object".split())
    for d in sorted(Path("/tmp/hsc583").iterdir()):
        days = []
        for f in d.glob("*.fits"):
            h = fits.getheader(f)
            w.writerow(
                [
                    d.name,
                    f.stem,
                    h["DATE-AVG"],
                    h["EXPTIME"],
                    h.get("PROP-ID"),
                    h.get("OBJECT"),
                ]
            )
            days.append(h["DATE-AVG"][:10])
        if days:
            print(d.name, collections.Counter(days))
