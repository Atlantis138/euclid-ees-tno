# P1-574: orbit refit with the 2019 HSC-SSP epoch — report

- **Study ID:** 2026-12-11-p1574-refit-2019
- **Protocol:** `PROTOCOL.md`, frozen at c617fd1. No amendments.
- **Run:** 2026-12-11 (UTC). Code: `code/refit2019.py`. Inputs: `results/MANIFEST.json`.

## Summary

- **[CALC]** The archived 2016–2023 fit is reproduced exactly: Δχ² = 0, Δa = 0.
- **[CALC]** Adding the five 2019 ITF positions (F1) gives the verdict **"2019 consistent with the 2016–2023 orbit"**:
  - the largest 2019 residual is 1.2σ;
  - Δχ² = 3.4 for 10 new data, against a limit of 23.2.
- **[CALC]** The 2019 opposition fills the gap between DES 2018 and Subaru 2020; the 2016–2023 span is unchanged. The elements move by ≤ 0.56σ, and σ(a) falls from 0.0063 to 0.0046 au.
- **[CALC]** F2, which uses this project's own centroids from all six PDR3 visits including the one not reported in the tracklet, gives the same picture: largest residual 1.7σ, Δχ² = 6.9 for 12 data.

## Results

| Fit | Data | χ² / d.o.f. | a (au) | e | i (°) | q (au) |
|---|---|---|---|---|---|---|
| Archived 2016–2023 (reproduced) | Euclid, DECam 2023, Subaru 2020, DES 2016/2018 | 16.48 / 34 | 43.0767 ± 0.0063 | 0.037704 ± 0.000078 | 0.50641 ± 0.00007 | 41.4525 ± 0.0045 |
| **F1: + 2019 ITF (5)** | as above + H200024 | 19.91 / 44 | **43.0799 ± 0.0046** | 0.037746 ± 0.000056 | 0.50638 ± 0.00006 | 41.4538 ± 0.0041 |
| F2: + own 2019 centroids (6) | as above + PDR3 visits | 23.39 / 46 | 43.0792 ± 0.0045 | 0.037737 ± 0.000054 | 0.50641 ± 0.00006 | 41.4535 ± 0.0041 |

Elements are heliocentric osculating (ecliptic J2000) at the archived epoch, with linear 1σ, as in the archived fit.

**F1 2019 residuals after the fit** (E, N, in arcsec; σ per axis 0.13–0.15″):

| UTC | E | N |
|---|---|---|
| 07:18:09 | −0.04 | +0.03 |
| 07:36:32 | −0.02 | −0.18 |
| 09:43:09 | +0.06 | +0.01 |
| 10:01:28 | −0.07 | 0.00 |
| 11:37:39 | +0.04 | −0.11 |

- Element shifts relative to the archived fit, in archived σ: a +0.51, e +0.54, i −0.40, q +0.29, Q +0.56.
- The residuals of the earlier data change by at most 0.07″.

## Interpretation

- The 2019 positions agree with the adopted orbit to within their uncertainties, so including them changes nothing substantive.
- They tighten a and e by about a quarter. The 2019 opposition now sits between DES 2018 and Subaru 2020.
- Which fit to quote is the owner's decision (R-02, R-11). The adopted orbit in the project documents is unchanged.

## Side observation (not investigated)

R-10 records that the review quotes a = 43.081 au, e = 0.0377 for a fit with χ² 19.9/44. F1 here happens to give χ² 19.91/44 and a = 43.0799 au. The review predates the 2019 data, and its data set is different, so this is presumably a coincidence. It is recorded here only so that nobody confuses the two fits.

## Limits

- σ for 2019 uses an assumed seeing of 0.8″, not one measured per visit.
- The ITF times are used as reported. They differ by about 37 s from the warp mid-times, which is 0.03″ of motion: negligible.
- The archived error model (a per-night 0.08″ Subaru term plus a shared 0.04″ term for 2020) is kept. The 2019 rows have their own site label, so they do not share the 2020 term.
