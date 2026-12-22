"""One-night ancillary scan, unable to supply two independent nights."""

from extension import *

rows = load(O / "jobs_late.json")
for r in rows:
    frame(r)
data = np.array(
    [np.load(W / ("sample/" + q["md5sum"] + ".npz"))["scores"] for q in rows]
)
z = score(rows, data)
mx = np.nanmax(z, 1)
ix = np.nanargmax(z[0])
print(mx[0], ix, np.sum(mx[1:] >= mx[0]), flush=True)
dump(
    O / "june.json",
    dict(
        grid=grid,
        scores=np.nan_to_num(z[0], nan=-999),
        maxima=np.nan_to_num(mx, nan=-999),
        best=ix,
        nights=len(set(r["caldat"] for r in rows)),
        n=len(rows),
        tail=(1 + np.sum(mx[1:] >= mx[0])) / (1 + np.isfinite(mx[1:]).sum()),
    ),
)
