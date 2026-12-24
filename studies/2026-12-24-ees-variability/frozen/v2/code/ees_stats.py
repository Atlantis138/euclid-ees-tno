"""Visit-level statistics: exposure -> visit GLS, pair statistic, constant-flux residual."""
import numpy as np

WINDOWS = [(0, 2), (2, 3), (3, 5), (5, 9), (9, 13), (13, 18)]


def gate(m, g):
    """Exposure mask after the frozen quality gates. Direction-neutral: only shape, mask, coverage and static-scene terms."""
    ok = m["status"] == "ok"
    ok &= ~(m["chi"] > g["chi_max"])
    ok &= (m["flags"] & g["flag_reject"]) == 0
    ok &= np.abs(np.nan_to_num(m["stat"])) < g["stat_max"]              # NaN when no static template is used
    ok &= m["sky"] < g["sky_max"]
    ok &= m["ntemp"] >= g["ntemp_min"]
    ok &= m["info"] >= g.get("info_min", 0.6)
    return ok


def visits(m, g, fbar=None):
    """GLS visit fluxes. Adds per-exposure and per-visit calibration terms proportional to the track-mean flux."""
    ok = np.where(gate(m, g))[0]
    vis = np.array(m["visit"])
    vs = [v for v in dict.fromkeys(vis[ok]) if (vis[ok] == v).sum() >= g.get("min_exp", 1)]
    ok = np.array([i for i in ok if vis[i] in vs], int)
    if len(ok) == 0:
        return dict(visit=[], t=np.zeros(0), f=np.zeros(0), C=np.zeros((0, 0)), n=np.zeros(0, int), chi_in=np.zeros(0), ok=ok)
    S = m["cov"][np.ix_(ok, ok)].copy() * g.get("var_scale", 1.0)
    ps = np.where(m["info"][ok] < 0.99, g.get("partial_scale", 1.0)**0.5, 1.0)      # partly masked cores
    S *= ps[:, None] * ps[None]
    if fbar is None:
        w = 1 / np.diag(S)
        fbar = max(0.0, float((m["flux"][ok] * w).sum() / w.sum()))
    S[np.arange(len(ok)), np.arange(len(ok))] += (g["cal_exp"] * fbar)**2 + g.get("add_exp", 0.0)**2
    A = (vis[ok][:, None] == np.array(vs)[None]).astype(float)
    Si = np.linalg.inv(S)
    C = np.linalg.inv(A.T @ Si @ A)
    W = C @ A.T @ Si
    f = W @ m["flux"][ok]
    r = m["flux"][ok] - A @ f
    ch = []
    for j in range(len(vs)):
        q = A[:, j] > 0
        ch.append(float(r[q] @ np.linalg.inv(S[np.ix_(q, q)]) @ r[q]))
    C = C + np.eye(len(vs)) * ((g["cal_visit"] * fbar)**2 + g.get("add_visit", 0.0)**2)
    return dict(visit=vs, t=(W @ m["mid"][ok]), f=f, C=C, n=A.sum(0).astype(int), chi_in=np.array(ch), ok=ok, fbar=fbar)


def pairs(v):
    """All visit pairs: lag (h), z^2, squared difference minus variance, variance."""
    n = len(v["f"])
    i, j = np.triu_indices(n, 1)
    V = v["C"][i, i] + v["C"][j, j] - 2 * v["C"][i, j]
    d = v["f"][i] - v["f"][j]
    lag = np.abs(v["t"][i] - v["t"][j]) * 24
    q = np.isfinite(V) & (V > 0)
    return dict(i=i[q], j=j[q], lag=lag[q], z2=(d**2 / np.where(q, V, 1))[q], ex=(d**2 - V)[q], V=V[q], d=d[q])


def window_mean(p, w, cap=16.0, col="z2"):
    q = (p["lag"] > w[0]) & (p["lag"] <= w[1])
    if not q.any():
        return np.nan
    x = p[col][q]
    return float(np.minimum(x, cap).mean() if cap else x.mean())


def constant_fit(v):
    """Q = min_mu (f - mu)' C^-1 (f - mu); returns Q, mu, sigma_mu, dof."""
    n = len(v["f"])
    if n < 2:
        return np.nan, np.nan, np.nan, 0
    Ci = np.linalg.inv(v["C"])
    s = Ci.sum()
    mu = float((Ci @ v["f"]).sum() / s)
    r = v["f"] - mu
    return float(r @ Ci @ r), mu, float(s**-0.5), n - 1
