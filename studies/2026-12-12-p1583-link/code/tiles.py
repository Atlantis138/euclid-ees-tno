from hsc import *

T = load()
ids = [36, 24, 48, 12, 60, 0, 69]
jobs = [
    ("pair" + str(i), *T(d)[i], f, 45, f == "Z")
    for i in ids
    for d, f in [(58758.36, "R"), (58779.33, "Z")]
]


def do(row):
    if not list((Path("/tmp/hsc583") / (row[0] + row[3])).glob("*.fits")):
        get(row)


if __name__ == "__main__":
    json.dump(jobs, open("results/pairs.json", "w"))
    list(cf.ThreadPoolExecutor(4).map(do, jobs))
