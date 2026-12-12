from maps import *

a = [
    r
    for r in json.load(open("results/noir.json"))
    if (r["caldat"] == "2023-12-30" and r["ifilter"][0] in "gz")
    or r["caldat"] in ("2023-12-26", "2023-12-29", "2024-01-03")
]
json.dump(a, open("results/extra.json", "w"))


def do(r):
    task(r)
    prep(r)


list(ThreadPoolExecutor(5).map(do, a))
