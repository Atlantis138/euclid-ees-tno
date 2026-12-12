"""P1-574: predict the 2023 Euclid DET positions from fits without Euclid (see ../PROTOCOL.md).

Uses the archived orbit.py dynamics and the residual construction of validation/code/refit.py,
from a copy of archive/euclid-ees/subaru in $WORK. Steps: setup, run.
"""
import argparse
import hashlib
import importlib.util
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent
REPO = HERE.parents[2]
CFG = json.loads((STUDY / "config/config.json").read_text())
OUT = STUDY / "results"
AS = 206264.806247


def save(name, obj):
    OUT.mkdir(exist_ok=True)
    (OUT / name).write_text(json.dumps(obj, indent=1) + "\n")


def cmd_setup(a):
    src = REPO / "archive/euclid-ees/subaru"
    dst = a.work / "subaru"
    if dst.exists():
        shutil.rmtree(dst)
    for sub in ["code", "validation/code", "validation/results", "results", "des/results/joint"]:
        shutil.copytree(src / sub, dst / sub)
    data = a.work / "data"
    if data.exists():
        shutil.rmtree(data)
    data.mkdir(parents=True)
    for name in ["single_phase1.json", "decam_pilot.json"]:
        shutil.copy2(REPO / "archive/euclid-ees/data" / name, data / name)
    print("copied to", dst)


def load_rows(a):
    """Observation rows by group, exactly as the B (refit-2019 F1) fit used them."""
    import csv
    d = a.work / "subaru"
    old = [dict(r, site="subaru", sigma_arcsec=.08, source="2020 Subaru baseline") for r in
           csv.DictReader((d / "results/subaru_astrometry.csv").open()) if r["peak"] == "1"]
    added = json.loads((d / "des/results/joint/added.json").read_text())
    spec = importlib.util.spec_from_file_location(
        "refit2019", REPO / "studies/2026-12-11-p1574-refit-2019/code/refit2019.py")
    r19 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(r19)
    h19 = r19.rows_f1()
    groups = dict(
        subaru2020=old + [r for r in added if r["site"] == "subaru"],
        des=[r for r in added if r["site"] == "decam"],
        h200024=h19,
    )
    order = old + added + h19  # B order
    return groups, order


class Problem:
    """Residuals for an arbitrary subset of epochs, with or without the 2023 Euclid+DECam term."""

    def __init__(self, a, rows, euclid_term):
        d = a.work / "subaru"
        for p in (str(d / "validation/code"), str(d / "code")):
            if p not in sys.path:
                sys.path.insert(0, p)
        from astropy.coordinates import solar_system_ephemeris
        from astropy.time import Time
        from scipy.linalg import cholesky
        import frozen
        from orbit import model, prepare_dynamics, topocenter
        from link import RV_SCALE
        frozen.SITES.setdefault(CFG.get("site_label_2019", "subaru2019"), frozen.SITES["subaru"])
        self.RV = RV_SCALE
        self.ctx = solar_system_ephemeris.set(str(a.kernel))
        self.ctx.__enter__()
        self.state, self.modern, self.ym, self.vc, self.meta, _, _ = model(
            "P1-574", False, "2023-12-31T01:33:00", d / "results/horizons", return_problem=True)
        self.t0 = self.meta["t0_tdb"]
        self.rows = rows
        self.euclid_term = euclid_term
        self.times = Time([r["utc"] for r in rows], scale="utc")
        self.sky = np.array([[float(r[k]) for k in ("ra_deg", "dec_deg")] for r in rows])
        self.scale = np.c_[np.cos(np.deg2rad(self.sky[:, 1])) * 3600, np.full(len(rows), 3600)]
        sigma = np.array([r["sigma_arcsec"] for r in rows])
        sites = np.array([r["site"] for r in rows])
        chips = (sites[:, None] == sites) & (sites[:, None] == "subaru")
        self.ext_l = cholesky(np.diag(sigma ** 2) + chips * .04 ** 2, lower=True)
        search = Time(np.r_[self.times.tdb.jd, self.t0 - 1.1, self.t0 + 1.1], format="jd", scale="tdb")
        end, start, mass, spl, _ = prepare_dynamics(self.t0, search)
        eyes = np.zeros((len(rows), 3))
        for s in set(sites):
            ix = sites == s
            eyes[ix] = topocenter(self.times[ix], frozen.SITES[s])
        self.dyn = end, start, mass, spl, eyes
        self.now_l = cholesky(self.vc, lower=True)
        n = self.meta["euclid"]
        self.ne = n
        self.vc_e = self.vc[:n, :n]  # Euclid DET only (per axis; axes independent in the archived model)

    def physical(self, p):
        return np.concatenate(self.state(p[:5], p[5] * self.RV))

    def ext_many(self, P):
        from orbit import propagate
        S = np.array([self.physical(p) for p in P])
        r = propagate(S, self.t0, self.times, dynamics=self.dyn)
        return (r - self.sky[None]) * self.scale[None]

    def residual_many(self, P):
        from scipy.linalg import solve_triangular
        ext = self.ext_many(P)
        out = []
        for p, e in zip(P, ext):
            arch = solve_triangular(self.ext_l, e, lower=True).ravel()
            if self.euclid_term:
                new = solve_triangular(self.now_l, self.modern(p[:5], p[5] * self.RV) - self.ym, lower=True)
                arch = np.r_[new.ravel(), arch]
            out.append(arch)
        return np.array(out)

    STEPS = np.array([2e-4, 2e-4, 2e-5, 2e-5, 1e-4, 2e-5])  # refit.py increments

    def fit(self, p0, free=range(6)):
        from scipy.optimize import least_squares
        free = list(free)
        base = np.array(p0, float)

        def full(q):
            p = base.copy()
            p[free] = q
            return p

        def res(q):
            return self.residual_many([full(q)])[0]

        def jac(q):
            P = []
            steps = self.STEPS[free]
            for k in range(len(free)):
                h = np.zeros(len(free))
                h[k] = steps[k]
                P += [full(q + h), full(q - h)]
            R = self.residual_many(P)
            return np.column_stack([(R[2 * k] - R[2 * k + 1]) / (2 * steps[k])
                                    for k in range(len(free))])
        out = least_squares(res, base[free], jac=jac, x_scale="jac", xtol=5e-9, ftol=5e-9)
        cov = np.linalg.inv(out.jac.T @ out.jac)
        return full(out.x), cov, float(out.fun @ out.fun), len(out.fun) - len(free), free

    def euclid_prediction(self, p, cov, free):
        """Predicted Euclid DET astrometry (tangent-plane arcsec), Jacobian and comparison."""
        n = self.ne

        def pred(q):
            return (self.modern(q[:5], q[5] * self.RV)[:n]).T.ravel()  # [E(11), N(11)]
        y = self.ym[:n].T.ravel()
        J = np.zeros((2 * n, len(free)))
        for k, j in enumerate(free):
            h = np.zeros(6)
            h[j] = self.STEPS[j]
            J[:, k] = (pred(p + h) - pred(p - h)) / (2 * self.STEPS[j])
        d = pred(p) - y  # calculated minus measured
        Cp = J @ cov @ J.T
        Cm = np.kron(np.eye(2), self.vc_e)
        C = Cp + Cm
        chi2 = float(d @ np.linalg.solve(C, d))
        # mean position over the 11 DET points
        w = np.ones(n) / n
        A = np.kron(np.eye(2), w[None, :])
        dm = A @ d
        Cpm, Cmm = A @ Cp @ A.T, A @ Cm @ A.T
        mahal_mean = float(np.sqrt(dm @ np.linalg.solve(Cpm + Cmm, dm)))
        # rate: slope of residual against time (arcsec/h), predicted rate minus measured
        return dict(chi2_pred=chi2, n_coord=2 * n, residual_en_arcsec=d.reshape(2, n).T.tolist(),
                    mean_offset_en_arcsec=dm.tolist(), mean_offset_arcsec=float(np.hypot(*dm)),
                    mean_offset_mahalanobis=mahal_mean,
                    prediction_cov_mean_en_arcsec2=Cpm.tolist(),
                    prediction_sigma_mean_major_arcsec=float(np.sqrt(np.linalg.eigvalsh(Cpm).max())),
                    prediction_sigma_mean_minor_arcsec=float(np.sqrt(max(np.linalg.eigvalsh(Cpm).min(), 0))),
                    ellipse_area_arcsec2=float(np.pi * CFG["ellipse_nsigma"] ** 2 * np.sqrt(max(np.linalg.det(Cpm), 0))),
                    residual_vector=d)

    def elements(self, p):
        from link import elements
        return dict(zip(("a_au", "e", "i_deg", "q_au", "Q_au"), elements(self.physical(p), self.t0).tolist()))

    def bound(self, p):
        try:
            return 0 < self.elements(p)["a_au"] < 1e4
        except Exception:
            return False


def euclid_times(a):
    from astropy.time import Time
    single = json.loads((a.work / "data/single_phase1.json").read_text())
    t = next(r for r in single["tracks"] if r["name"] == "P1-574")
    obs = sorted((p for p in t["points"] if p.get("used")), key=lambda p: p["jd"])
    return np.array([p["jd"] for p in obs])


def rate_offset(jd, d, n):
    """Slope of calculated-minus-measured in arcsec/h (E, N)."""
    th = (jd - jd.mean()) * 24
    r = d.reshape(2, n)
    return [float(np.polyfit(th, r[k], 1)[0]) for k in range(2)]


def b_params():
    st = json.loads((REPO / "studies/2026-12-11-p1574-refit-2019/results/f1.json").read_text())
    return st


def cmd_run(a):
    sha = hashlib.file_digest(a.kernel.open("rb"), "sha256").hexdigest()
    assert sha == CFG["kernel_sha256"], "unexpected kernel"
    groups, order = load_rows(a)
    jd = euclid_times(a)
    results = dict(study=CFG["study_id"], kernel_sha256=sha, groups={k: len(v) for k, v in groups.items()})

    # R0: reproduce B with the Euclid term
    t = time.time()
    pr = Problem(a, order, euclid_term=True)
    e0 = json.loads((a.work / "subaru/validation/results/frozen_orbit.json").read_text())["fit_parameters"]
    pB, covB, chi2B, dofB, free = pr.fit(e0)
    elB = pr.elements(pB)
    ref = CFG["b_reference"]
    r0 = dict(chi2=chi2B, dof=dofB, elements=elB, params=pB.tolist(),
              d_chi2=abs(chi2B - ref["chi2"]), d_a=abs(elB["a_au"] - ref["a_au"]), seconds=time.time() - t)
    # reference precision: f1.json stores chi2 to full precision
    f1 = b_params()["fit"]
    r0["d_chi2_full"] = abs(chi2B - f1["chi2"])
    r0["d_a_full"] = abs(elB["a_au"] - f1["elements"]["a_au"])
    r0["passed"] = bool(r0["d_chi2_full"] <= CFG["reproduction_tolerance"]["chi2_abs"]
                        and r0["d_a_full"] <= CFG["reproduction_tolerance"]["a_au_abs"])
    results["R0"] = r0
    print("R0", json.dumps({k: v for k, v in r0.items() if k != "params"}))
    save("backcast.json", results)
    if not r0["passed"]:
        raise SystemExit("R0 failed: stop")

    thr = CFG["chi2_threshold_22"]
    for name in ("T1", "T2"):
        t = time.time()
        rows = [r for g in CFG["fits"][name] for r in groups[g]]
        pr = Problem(a, rows, euclid_term=False)
        p, cov, chi2, dof, free = pr.fit(pB)
        ev = pr.euclid_prediction(p, cov, free)
        d = ev.pop("residual_vector")
        ev["rate_offset_en_arcsec_per_h"] = rate_offset(jd, d, pr.ne)
        ev.update(fit_chi2=chi2, fit_dof=dof, n_rows=len(rows), elements=pr.elements(p), params=p.tolist(),
                  verdict="consistent" if ev["chi2_pred"] <= thr else "tension",
                  chance_scale=CFG["density_per_deg2"] * ev["ellipse_area_arcsec2"] / 3600 ** 2,
                  seconds=time.time() - t)
        results[name] = ev
        print(name, json.dumps({k: ev[k] for k in ("chi2_pred", "mean_offset_arcsec", "mean_offset_mahalanobis",
                                                    "prediction_sigma_mean_major_arcsec", "rate_offset_en_arcsec_per_h",
                                                    "fit_chi2", "fit_dof", "verdict", "chance_scale")}))
        save("backcast.json", results)

    g = CFG["profile_rv_au_per_day"]
    rv_grid = np.arange(g["min"], g["max"] + g["step"] / 2, a.rv_step or g["step"])
    for name in ("T3", "T4"):
        t = time.time()
        rows = [r for gname in CFG["fits"][name] for r in groups[gname]]
        pr = Problem(a, rows, euclid_term=False)
        nodes = []
        # walk outward from B's radial velocity so each node starts near its neighbour
        k0 = int(np.argmin(abs(rv_grid - pB[5] * pr.RV)))
        for direction in (range(k0, len(rv_grid)), range(k0 - 1, -1, -1)):
            start = pB.copy()
            for k in direction:
                p0 = start.copy()
                p0[5] = rv_grid[k] / pr.RV
                try:
                    p, cov, chi2, dof, free = pr.fit(p0, free=range(5))
                except Exception as exc:  # singular or failed node
                    nodes.append(dict(rv=float(rv_grid[k]), error=str(exc)))
                    continue
                if not pr.bound(p):
                    nodes.append(dict(rv=float(rv_grid[k]), bound=False, fit_chi2=chi2))
                    continue
                start = p
                ev = pr.euclid_prediction(p, cov, free)
                d = ev.pop("residual_vector")
                nodes.append(dict(rv=float(rv_grid[k]), bound=True, fit_chi2=chi2, fit_dof=dof,
                                  delta_au=float(p[4]), a_au=pr.elements(p)["a_au"], e=pr.elements(p)["e"],
                                  chi2_pred=ev["chi2_pred"], mean_offset_en_arcsec=ev["mean_offset_en_arcsec"],
                                  mean_offset_arcsec=ev["mean_offset_arcsec"],
                                  prediction_sigma_mean_major_arcsec=ev["prediction_sigma_mean_major_arcsec"],
                                  rate_offset_en_arcsec_per_h=rate_offset(jd, d, pr.ne)))
        nodes.sort(key=lambda n: n["rv"])
        b = [n for n in nodes if n.get("bound")]
        ok = [n for n in b if n["chi2_pred"] <= thr]
        offs = np.array([n["mean_offset_en_arcsec"] for n in b]) if b else np.zeros((0, 2))
        summ = dict(n_nodes=len(nodes), n_bound=len(b), n_pass=len(ok),
                    rv_pass_range=[ok[0]["rv"], ok[-1]["rv"]] if ok else None,
                    min_chi2_pred=min((n["chi2_pred"] for n in b), default=None),
                    rv_at_min=min(b, key=lambda n: n["chi2_pred"])["rv"] if b else None,
                    mean_offset_extent_en_arcsec=[offs.min(0).tolist(), offs.max(0).tolist()] if b else None,
                    max_prediction_sigma_arcsec=max((n["prediction_sigma_mean_major_arcsec"] for n in b), default=None),
                    seconds=time.time() - t, nodes=nodes)
        results[name] = summ
        print(name, json.dumps({k: v for k, v in summ.items() if k != "nodes"}))
        save("backcast.json", results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("step", choices=["setup", "run"])
    p.add_argument("--kernel", type=Path, default=Path("/tmp/euclid-ees-tno-work/kernels/de440s.bsp"))
    p.add_argument("--work", type=Path, default=Path("/tmp/euclid-ees-tno-work/backcast2023"))
    p.add_argument("--rv-step", type=float, default=None, help="override profile step (amendment only)")
    a = p.parse_args()
    globals()["cmd_" + a.step](a)


if __name__ == "__main__":
    main()
