from hsc import *

T = load()
jobs = []
for d in [58430, 58779, 59137]:
    for f in "GRIZ":
        x, y = T(d)[36]
        jobs.append(("ssp" + str(d), x, y, f, 12, True))
for d in [58430, 58779, 59137]:
    for f in "GIZR":
        x, y = T(d)[36]
        jobs.append(("la" + str(d), x, y, f, 12, False))
list(cf.ThreadPoolExecutor(4).map(get, jobs))
