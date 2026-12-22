"""Internal cross-prediction. Image selection has already used the full VIS motion."""

from orbits import *


def compare():
    r = load(O / "orbits.json")["2017_None_0.08"]
    p0 = np.array(r["p"])
    gr = early_groups()

    # Hold the second HSC group or all but one VIS point. Correlation of VIS errors retained.
    def details(kind):
        keep = np.ones(26, dtype=bool)
        if kind == "vis_motion":
            keep[:20] = False
            keep[10:12] = True
        elif kind == "oct_late":
            keep[22:24] = False
        elif kind == "oct_early":
            keep[20:22] = False
        elif kind == "year2017":
            keep[24:] = False
        C = np.kron(cov[:-1, :-1], np.eye(2))
        V = np.zeros((26, 26))
        V[:20, :20] = C
        V[20:, 20:] = np.eye(6) * 0.08**2
        L = np.linalg.cholesky(V[keep][:, keep])

        def res(p):
            return np.concatenate(
                [(modern(p[:5], p[-1] / K)[:-1] - y[:-1]).ravel()]
                + [residual(fn(p), q).ravel() for fn, q, e in gr]
            )

        def cost(p):
            return np.linalg.solve(L, res(p)[keep])

        fit = least_squares(cost, p0, x_scale="jac", jac="3-point", max_nfev=300)
        p = fit.x
        dp = np.diag([2e-5, 2e-5, 2e-6, 2e-6, 1e-5, 1e-5])
        J = np.column_stack([(res(p + d) - res(p - d)) / (2 * d.max()) for d in dp])
        # Linearized covariance of the held residual including correlation with retained data.
        M = np.eye(len(V))[~keep]
        M[:, keep] -= (
            J[~keep] @ np.linalg.pinv(np.linalg.solve(L, J[keep])) @ np.linalg.inv(L)
        )
        S = M @ V @ M.T
        v = res(p)[~keep]
        chi = v @ np.linalg.solve(S, v)
        el = elements(physical(p), t0)
        print(kind, fit.success, np.round([chi, np.max(abs(v)), el[0], *p[4:]], 4))
        return dict(
            p=p,
            converged=fit.success,
            el=el,
            r=v,
            sigma=np.sqrt(np.diag(S)),
            held_chi2=chi,
            training_chi2=fit.fun @ fit.fun,
            added=r["chi2"] - fit.fun @ fit.fun,
        )

    dump(
        O / "omission.json",
        clean(
            {k: details(k) for k in ["vis_motion", "oct_late", "oct_early", "year2017"]}
        ),
    )


if __name__ == "__main__":
    compare()
