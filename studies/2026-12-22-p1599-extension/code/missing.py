from west import *

jobs = [(350, 359.999999, y, y, "decam") for y in range(2012, 2016)]
jobs += [
    (330, 359.999999, 1995, 2014, i) for i in ["mosaic_1", "mosaic_1_1", "mosaic_2"]
]
if __name__ == "__main__":
    list(Pool(3).map(query, jobs))
    inventory([r for f in (W / "noir").glob("*.json") for r in load(f)[1:]])
