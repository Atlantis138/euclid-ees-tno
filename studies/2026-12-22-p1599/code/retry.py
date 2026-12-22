from fit import *
import multiprocessing as mp
import warnings

warnings.filterwarnings("ignore")
s = load(O / "link_itf.json")["tests"]
ls = load(O / "itf.json")["leads"]
threshold = 25 + load(O / "family.json")["nominal"]["None"]["chi2"]


def run(r):
    a = ls[r["index"]]
    x = np.array(a["obs"])
    key = a["key"]
    try:
        fn = track(Time(x[:, 0], format="mjd"), site(key[-3:]))
        f = solve(r.get("p", a["initial"]), [(fn, x[:, 1:], 0.30)])
        z = {
            k: f[k]
            for k in [
                "chi2",
                "dof",
                "p",
                "maxz",
                "vis_chi",
                "el",
                "p5_res",
                "converged",
            ]
        }
        if z["chi2"] < threshold and np.linalg.norm(z["p5_res"]) < 3:
            print(key, z, flush=True)
        return dict(key=key, index=r["index"], **z)
    except Exception as e:
        return dict(key=key, index=r["index"], error=str(e))


if __name__ == "__main__":
    system()
    with mp.get_context("fork").Pool(2) as pool:
        z = pool.map(
            run,
            [r for r in s if not r.get("converged") or r.get("chi2", 1e6) < threshold],
            chunksize=5,
        )
    dump(O / "retry.json", z)
