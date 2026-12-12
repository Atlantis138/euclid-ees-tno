from hsc import *
from refit import t0

fit = json.load(open("results/joint.json"))[:2]
day = 58758.36
q = propagate(np.array([r["state"] for r in fit]), t0, Time([day], format="mjd"))[:, 0]
print(q, flush=True)
list(
    cf.ThreadPoolExecutor(2).map(
        get, [("test" + str(i), x, y, "R", 45, False) for i, (x, y) in enumerate(q)]
    )
)
