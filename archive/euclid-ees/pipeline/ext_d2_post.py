"""D2 post-hoc (added after seeing D2, DECISIONS_EXT D11): restrict the NISP blank tracks to positions that are
empty in Legacy Survey DR10 (r and i, S/N < 3 within 1.5" of each epoch's position), as the real candidates
sit on empty VIS sky. Same LS test is applied to the real candidates' positions.

usage: python3 ext_d2_post.py   -> data/ext_d2_post.json
"""
import concurrent.futures as cf

import numpy as np

from common import load, log, save
from ext_common import tracks
import ext_bc_search as S


def ls_empty(ra, de):
    r = S.ls_check(ra, de)
    if "error" in r:
        return None, r
    return all((v or 0) < 3 for v in r.values()), r


def track_positions(t, off):
    out = []
    for e in t["epochs"]:
        de = e["dec"] + off[1] / 3600
        ra = e["ra"] + off[0] / 3600 / np.cos(np.radians(de))
        out.append((ra, de))
    return out


def main():
    d = load("ext_d2_nisp.json")
    T = tracks()
    jobs = []
    for n, fk in d["fakes"].items():
        for k, v in fk.items():
            jobs.append((n, k, v["offset"], v["snr"]))
    for n, v in d["real"].items():
        jobs.append((n, "real", (0.0, 0.0), v))

    def one(j):
        n, k, off, snr = j
        res = [ls_empty(ra, de) for ra, de in track_positions(T[int(n)], off)]
        empty = all(r[0] for r in res if r[0] is not None)
        return n, k, empty, snr, [r[1] for r in res]

    out = []
    with cf.ThreadPoolExecutor(6) as ex:
        for r in ex.map(one, jobs):
            out.append(r)
    fakes = [r for r in out if r[1] != "real"]
    real = [r for r in out if r[1] == "real"]
    hit = lambda s: any((v or 0) >= 5 for v in s.values())   # noqa: E731
    fe = [r for r in fakes if r[2]]
    p_all = np.mean([hit(r[3]) for r in fakes])
    p_emp = np.mean([hit(r[3]) for r in fe]) if fe else None
    from scipy.stats import binom
    nreal = sum(hit(r[3]) for r in real)
    save("ext_d2_post.json", dict(
        note="POST-HOC (D11). Blank tracks kept only if Legacy Survey DR10 r,i matched-filter S/N < 3 within 1\" "
             "of every epoch position.",
        n_fake=len(fakes), n_fake_ls_empty=len(fe), p_any_band_snr5_all=float(p_all),
        p_any_band_snr5_ls_empty=None if p_emp is None else float(p_emp),
        n_fake_ls_empty_hits=int(sum(hit(r[3]) for r in fe)),
        real_ls_empty={r[0]: r[2] for r in real}, n_real_hits=int(nreal),
        binom_p_ge_12_of_18_ls_empty=None if p_emp is None else float(binom.sf(11, 18, p_emp))))
    log("blank all p=%.3f; LS-empty %d/%d p=%s" % (p_all, len(fe), len(fakes), p_emp))


if __name__ == "__main__":
    main()
