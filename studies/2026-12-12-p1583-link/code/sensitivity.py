from refit import *
import start

for k, n, shift, *rest in json.load(open("results/gaia18.json")):
    if n < 3:
        continue
    r = next(r for r in R if r["ID"] == k)
    for a, b, c in zip(["ra", "dec"], shift, [3582000, 3600000]):
        r[a] = float(r[a]) - b / c
for sig in [0.15, 1e5]:
    aa = model(
        "583",
        False,
        None,
        Path("results"),
        decam_floor=np.sqrt(sig**2 - 0.103**2),
        rv_grid=[0],
    )[0][0]
    print(sig, aa[1][-1], aa[2][-1, -1] ** 0.5, aa[4])
