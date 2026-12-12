# P1-574: predicting the 2023 Euclid positions without Euclid — protocol

Study ID and registration time (UTC) · 2026-12-12-p1574-backcast-2023, registered in the commit that adds this file.

## Question and scope

The 2023 Euclid arc (12.5 h) fixes position and rate but not an orbit. The 2020 Subaru
recovery searched a 20.34 arcmin² corridor along the bound-orbit family that this arc
allows. Could the 2020 source, and the earlier epochs found around predictions that used
Euclid, belong to a different object than the Euclid source?

This study removes the Euclid DET and DECam 2023 positions from the fit. It fits only earlier
epochs and asks whether the resulting orbit predicts the Euclid positions and rate.

Outside scope: new pixel measurements, the CFHT epochs, the adopted orbit, MPC status.
A pass does not confirm P1-574. A failure would reopen the 2020↔2023 linkage, and the
owner would decide on it (AGENTS.md).

## Inputs and independence

- Fit inputs as in the adopted solution B (`studies/2026-12-11-p1574-refit-2019`, F1):
  Subaru 2020 (4 nights, archived error model), DES 2016/2018 (`archive/euclid-ees/subaru/des/results/joint/added.json`),
  H200024 2019 (5 ITF positions, σ model of the refit-2019 study).
- Evaluation data: the 11 Euclid DET positions in `archive/euclid-ees/data/single_phase1.json`, with the archived error model
  and Euclid observer vectors from the archived Horizons cache (`500@-680` relative to the barycentre).
- **Not independent.** The Euclid positions were the discovery data, and they were inspected long ago.
  Subaru 2020, DES and the 2019 tracklet were each found or tested near predictions from orbits that used Euclid.
  The test therefore measures internal consistency of the linkage, not a blind prediction. It is labelled exploratory,
  with criteria fixed here before the Euclid-free fits are run.
- DECam 2023 is excluded from both sides: it is exploratory and was itself selected near the Euclid track.

## Method

- Code: archived `subaru/code/orbit.py` (dynamics: Sun + four giant planets from DE440s, light time) and the residual
  construction of `subaru/validation/code/refit.py`, both run from a copy in `$WORK`. The Euclid observation model
  (`model(...)["astrometry"]`) is evaluated but its residual term is dropped from the fit.
- Check first (R0): with the Euclid term included, reproduce B (χ² 19.91/44, a 43.0799 AU) within χ² 0.01 and a 1e-5 AU.
  If R0 fails, stop and report.
- Fits (6 free parameters, the archived 2023-epoch parameterisation, started from B):
  - **T1** DES 2016/2018 + 2019 + Subaru 2020 (arc 2016–2020).
  - **T2** 2019 + Subaru 2020 (two oppositions).
  - **T3** Subaru 2020 alone (4 nights over 3 days). Not determined in 6D: profile over the radial velocity grid of
    `orbit.py` (−0.004…0.004 AU/d, step 1e-5), 5 parameters per node, bound orbits only.
  - **T4** 2019 alone (5 positions over 4.3 h): same profile as T3.
- Prediction: for each fit, the predicted Euclid astrometry (11 DET positions) and its linear covariance J C Jᵀ.
- Chance-alignment scale: the area of the 3σ prediction ellipse for the mean Euclid position times the survey
  density N(<25) = 7.0 deg⁻². This is an order-of-magnitude scale, not a probability with a defined trial factor.

## Evaluation

| Outcome | Statistic and threshold | Interpretation |
|---|---|---|
| T1 / T2 consistent | χ²_pred over the 22 Euclid coordinates, covariance = measurement + prediction, ≤ 40.29 (χ²₂₂ 0.99) | The earlier epochs alone predict the Euclid track |
| T1 / T2 tension | χ²_pred > 40.29 | Report offset and rate difference; the linkage needs review |
| T3 / T4 | For each bound node: χ²_pred; report minimum, the node range with χ²_pred ≤ 40.29, and the sky extent of the predicted mean position across bound nodes | Shows whether one short arc constrains 2023 at all; no pass/fail |

Also reported, not graded: the 2D offset of the mean Euclid position (arcsec and in σ of the prediction), the
predicted vs measured rate, and the chance-alignment scale.

Stopping rule: one run of each fit. Any change after seeing results goes in an amendment and is labelled post hoc.

## Amendments

<!-- Append the UTC time, prior exposure to results, change, reason and impact on independence. -->
