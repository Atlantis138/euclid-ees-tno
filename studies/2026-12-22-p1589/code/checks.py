from base import *
from hs import *
from search import read, xy, sample, scale
from fit import *
from collections import Counter
from scipy.ndimage import gaussian_filter as gf


def panels():
    out = []
    for tile in ["test", "central", "east", "west", "south"]:
        gs, times, images = read(tile)
        a = load(O / ("scan_" + tile + ".json"))
        for test in a["tests"]:
            for rank, r in enumerate(test["leads"]):
                if r["minimum"] < 3:
                    continue
                item = dict(
                    tile=tile,
                    rank=rank,
                    angle=test["angle"],
                    minimum=r["minimum"],
                    scores=r["scores"],
                )
                item["n"] = []
                item["positive"] = []
                item["interleaved"] = []
                for pix, t, g, pos, N in zip(
                    images, times, gs, r["path"], test["noise"]
                ):
                    coords = (
                        xy(g, pos)[None, :]
                        + (t - t.mean())[:, None] * test["vel"] * 24 / 0.25
                    )
                    val = np.array(
                        [sample(img, q[None])[0] for img, q in zip(pix, coords)]
                    )
                    item["n"].append(np.isfinite(val).sum())
                    item["positive"].append((val > 0).sum())
                    item["interleaved"].append(
                        [
                            float(
                                np.nansum(v) / np.sqrt(max(1, np.isfinite(v).sum())) / N
                            )
                            for v in (val[::2], val[1::2])
                        ]
                    )
                out.append(item)
    print("count", len(out))
    dump(O / "proposal_checks.json", out)
    fig, axes = plt.subplots(8, 3, figsize=(8, 15), layout="constrained")
    for i, (tile, angle, rank) in enumerate(
        [("central", 0, 0), ("south", 45, 0)] + [("south", 0, k) for k in range(6)]
    ):
        gs, times, images = read(tile)
        a = load(O / ("scan_" + tile + ".json"))
        test = next(q for q in a["tests"] if q["angle"] == angle)
        r = test["leads"][rank]
        for j, (pix, t, g, pos, N) in enumerate(
            zip(images, times, gs, r["path"], test["noise"])
        ):
            coords = (
                xy(g, pos)[None, :] + (t - t.mean())[:, None] * test["vel"] * 24 / 0.25
            )
            delta = np.stack(np.meshgrid(np.arange(-24, 25), np.arange(-16, 17)), -1)
            samples = np.array([sample(img, q + delta) for img, q in zip(pix, coords)])
            z = np.nansum(samples, 0) / np.sqrt(len(samples)) / N
            ax = axes[i, j]
            ax.imshow(z, origin="lower", vmin=-4, vmax=8, cmap="gray")
            ax.set_xticks([])
            ax.set_yticks([])
            ax.add_patch(plt.Circle((24, 16), 4, fill=False, color="#ffb53b"))
            if i == 0:
                ax.set_title("October " + str(j + 15))
            if not j:
                ax.set_ylabel(
                    "Central"
                    if not i
                    else "Rotated +45°" if i == 1 else "South " + str(i - 1)
                )
    fig.savefig(O / "comparisons.png", dpi=120)


def skybot():
    out = load(O / "identity.json")
    h = load(O / "training.json")[1]
    for j in range(3):
        try:
            q = {
                "-ep": h["mjd"] + 2400000.5,
                "-ra": h["psf"]["radec"][0],
                "-dec": h["psf"]["radec"][1],
                "-rd": 0.2,
                "-mime": "text",
                "-loc": "T09",
                "-output": "all",
                "-filter": "0",
            }
            f = fetch(
                f"id/16redo{j}.txt",
                "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php",
                params=q,
            )
            out.append(dict(engine="sky", epoch="16retry", response=f.read_text()))
            if "# Flag: 1" in f.read_text():
                break
        except Exception as e:
            print(e)
        time.sleep(2**j)
    summary = {}
    for r in out:
        if r["engine"] == "jpl":
            continue
        rows = []
        for line in r.get("response", "").splitlines():
            if "|" in line and not line.startswith("#"):
                pieces = line.split("|")
                rows.append(
                    dict(
                        name=pieces[1].strip(),
                        sep=float(pieces[7]),
                        velocity=[float(x) for x in pieces[8:10]],
                        err=float(pieces[6]),
                    )
                )
        summary[r["epoch"]] = sorted(rows, key=lambda r: r["sep"])[:3]
    dump(O / "sky_check.json", summary)


if __name__ == "__main__":
    panels()
    skybot()
