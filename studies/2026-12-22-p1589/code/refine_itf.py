"""Retry the ancillary, failed fast fits with longer iterations and central differences."""

from vet import *
from fit import site

test = load(O / "consistency.json")["trial_ITF"]
leads = load(O / "itf.json")["leads"]
profile = load(O / "profile.json")
gr = groups(load(O / "hold.json") + load(O / "training.json"))
out = []
for r in test:
    if r["converged"]:
        continue
    data = leads[r["index"]]
    a = np.array(data["obs"])
    fn = track(Time(a[:, 0], format="mjd"), site(data["key"][-3:]))
    start = min(profile, key=lambda t: abs(t["s"] - r["s"]))["p"]
    f = solve(start, gr + [(fn, a[:, 1:], 0.3)])
    out.append(
        dict(
            index=r["index"],
            key=data["key"],
            chi2=f["chi2"],
            converged=f["converged"],
            maxz=f["maxz"],
            dof=f["dof"],
        )
    )
dump(O / "itf_retry.json", out)
print(len(out), sum(x["converged"] for x in out), min(x["chi2"] for x in out))
