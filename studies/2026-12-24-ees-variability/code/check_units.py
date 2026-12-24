"""Unit tests that need no downloaded data: signed fluxes, covariance, statistics, light-curve integrals."""
import numpy as np

import ees_stats as es
from ees_lc import amp, relative_flux
from s11_case import limits, ratio_profile

g = dict(chi_max=3, flag_reject=0, stat_max=0.2, sky_max=1e9, ntemp_min=0, info_min=0.8, partial_scale=1.0, cal_exp=0.0, cal_visit=0.0)


def fake(flux, var, visit):
    n = len(flux)
    return dict(status=np.array(["ok"] * n), chi=np.ones(n), flags=np.zeros(n, int), stat=np.zeros(n), sky=np.zeros(n), ntemp=np.full(n, 9), info=np.ones(n), visit=visit, flux=np.array(flux, float), var=np.array(var, float), cov=np.diag(np.array(var, float)), mid=np.arange(n) / 24)


m = fake([-1.0, -2.0, 3.0, 5.0], [1, 1, 1, 4], ["a", "a", "b", "b"])                        # negative fluxes stay negative
v = es.visits(m, g)
assert np.allclose(v["f"], [-1.5, 3.4]) and np.allclose(np.diag(v["C"]), [0.5, 0.8])
p = es.pairs(v)
assert np.allclose(p["z2"], 4.9**2 / 1.3) and np.allclose(p["ex"], 4.9**2 - 1.3)
Q, mu, s, d = es.constant_fit(v)
assert np.isclose(Q, 4.9**2 / 1.3) and d == 1 and mu < 1
m["cov"] = m["cov"] + 0.3                                                                     # a fully shared error leaves differences unchanged
assert np.allclose(es.pairs(es.visits(m, g))["z2"], p["z2"])
m["stat"][0] = 0.5                                                                            # gate removes an exposure without looking at its sign
assert es.gate(m, g).tolist() == [False, True, True, True]
assert np.isclose(-2.5 * np.log10((1 - amp(1.5)) / (1 + amp(1.5))), 1.5)
for k in ("sin", "double", "eclipse"):
    x = relative_flux(k, np.linspace(0, 10, 4000), 1e-4, 10.0, 0.13, 1.0)
    assert x.min() > 0 and abs(-2.5 * np.log10(x.min() / x.max()) - 1.0) < 0.02, k
long = relative_flux("sin", np.linspace(0, 10, 400), 10.0, 10.0, 0.0, 1.0, nsub=50)              # integration over a full period gives a constant
assert np.ptp(long) < 1e-6
r = np.arange(-1, 3, 0.001)
C = np.diag([0.01, 0.01])
c = ratio_profile(np.array([1.0, 0.2]), C, r)
assert abs(r[c.argmin()] - 0.2) < 0.002 and limits(r, c)[0] < 0.2 < limits(r, c)[1]
z = np.random.default_rng(3).multivariate_normal([1, 0.2], C, 4000)
cov = np.mean([ratio_profile(q, C, np.array([0.2]))[0] < 3.841 for q in z])
assert 0.94 < cov < 0.96
print("all unit tests pass")
