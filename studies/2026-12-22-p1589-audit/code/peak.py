"""Convert the single frozen DECam maximum into a targeting state. No refit."""

from cross import *


def peak():
    top = max(load(R / "frozen.json"), key=lambda a: a["score"])
    assert np.isclose(top["s"], -0.056) and np.isclose(top["t"], 0.8)
    rows = load(R / "transport.json")
    return CubicSpline(
        [a["s"] for a in rows],
        [np.array(a["p"]) + top["t"] * np.array(a["axis"]) for a in rows],
    )(top["s"])


if __name__ == "__main__":
    p = peak()
    f = geometry()[0]
    cost = np.sum(f(p) ** 2)
    result = dict(
        p=p,
        state=physical(p),
        epoch_tdb=t0,
        el=elements(physical(p), t0),
        chi=cost,
        delta=cost - read("fit_link")["chi2"],
        maxz=np.max(abs(f(p))),
        p5_res=(modern(p[:5], p[5] / K) - y)[-1],
    )
    print(result)
    save("peak", result)
