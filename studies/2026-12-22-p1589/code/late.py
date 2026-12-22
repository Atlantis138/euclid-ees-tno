"""Four r exposures in June 2025. Descriptive only."""

from extension import *

data = []
for r in load(O / "jobs_late.json"):
    if not r.get("files"):
        continue
    frame(r)
    data.append(np.load(W / ("sample/" + r["md5sum"] + ".npz"))["scores"])
out = dict(n=len(data))
if data:
    Z = np.array(data)
    n = np.isfinite(Z).sum(0)
    score = np.nansum(np.clip(Z, -4, 4), axis=0) / np.sqrt(n)
    score[n < 3] = np.nan
    score = (score - np.nanmedian(score[1:])) / mad(score[1:])
    if np.isfinite(score[0]).any():
        i = int(np.nanargmax(score[0]))
        train = load(O / "extension_recent.json")
        out.update(
            grid=grid,
            scores=np.where(np.isfinite(score[0]), score[0], -999),
            count=n[0],
            best_s=grid[i],
            maximum=score[0, i],
            nominal=score[0, 860] if np.isfinite(score[0, 860]) else None,
        )
        if train["passed"]:
            v = score[0, train["best_index"]]
            out["selected"] = v if np.isfinite(v) else None
dump(O / "extension_late.json", out)
print({k: v for k, v in out.items() if k not in ["grid", "scores", "count"]})
