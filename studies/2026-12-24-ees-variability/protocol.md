# Protocol: short-timescale variability of faint trans-Neptunian candidates in the Euclid Ecliptic Survey

> **Published copy, 24 December 2026.** One clause in Section 1 was removed because it paraphrases private correspondence. The frozen original has SHA-256
> `e4ad540dd273aa33bf1195725401023d652eb2f16afe11e85f998f1782c204ab`, as listed in `frozen/v2/FREEZE.json`. Nothing else was changed.
> The protocol was frozen locally before the main sample was measured. It was committed here afterwards, so this is not a public pre-registration.

Private study. This file and `config/config.yaml` are frozen together with the code by `code/freeze.py`, which writes a UTC time,
SHA-256 list and a read-only copy to `frozen/`. This is a local snapshot, not a third-party registration.

## 1. What was known before freezing

- The brief: P1-417 is suspected (from image review) to have faded to about one fifth; [clause about unpublished material removed];
  aperture trials of P1-112 and P1-338 gave nominal p = 0.081 and 0.304.
- The objects were discovered on these same exposures. This is an independent reduction, not independent data.
- `data/compare_only.csv` and the repository's per-object magnitudes were NOT opened. No flux of a PRIMARY, EXTENSION or CASE target
  was computed before the freeze. Pixel strips of all targets were downloaded sealed. Development used the two PILOT targets,
  empty tracks, injections and field stars in the strips (the target neighbourhood is excluded from the source lists).

## 2. Samples

| Family | Objects | Use |
|---|---|---|
| A-primary | 428 (batch A, role PRIMARY) | primary population test and primary BH family |
| B-extension | 101 (batch B, role EXTENSION) | secondary, reported separately |
| P1-417 | 1 | directed case, Section 7 |
| Pilots | 2 | development and regression only |

Control sky: every target field is assigned to `dev` (30 %) or `hold` (70 %) by a CRC32 hash of its label (`s08_controls.split_of`).

## 3. Measurement

1. Exposures: long VIS_QUAD DET frames; key target + file. Real quadrant WCS. Mid-time = MJD-OBS + EXPTIME/2 + 9.64 s (UTC).
2. Motion: five-parameter fit (position, rate, 1/Delta with prior 0.025 +- 0.015 AU^-1) to the reported positions with their quoted
   covariance plus 5 mas, using the real Euclid position. Not a distance measurement. No re-centring on the images, ever.
3. Flux: `ees_scene.py`. Trailed ePSF at the predicted position, static scene marginalised with a posterior from other visits only,
   local background prior. Negative fluxes are kept. Unit: microJy (header FLXSCALE x relative zero point); relative photometry only.
4. Exposure gates (direction-neutral, config `gate`): at least 8 px from the quadrant edge, unmasked PSF information >= `info_min`,
   shape chi2 below `chi_max`, |static flux under the target| < `stat_max`, at least `ntemp_min` template exposures.
   Exposures with partly masked cores get their variance multiplied by `partial_scale`.
5. Visits: GLS mean of the accepted exposures; covariance includes the shared template term, a per-exposure and a per-visit calibration term.
6. Second method: 2.5 px aperture with same-sky reference subtraction (`ees_aper.py`).

## 4. Acceptance of the error model (holdout controls, evaluated once after freezing)

Empty tracks and end-to-end constant injections on `hold` fields, magnitudes and seeds not used in development.
- A1 empty-track visit pulls: |mean| < 0.10, 68 % half-width 0.90-1.10, fraction beyond 4 sigma < 0.1 %.
- A2 injected constant sources: mean recovered/true flux within 2 % at every magnitude.
- A3 constant sources, nominal chi2 p-values: fraction p < 0.05 at most 0.065 and p < 0.01 at most 0.015.
- A4 real field stars at VIS 23.5-25.8: visit pull 68 % half-width at most 1.15. This item was already evaluated before the freeze, on stars
  from all fields (1,120 stars, half-width 0.90-1.00 at VIS 23.5-25.5 and 1.14 for 49 stars at 25.5-26.2); it is not a blind check.
A failed item is reported and the affected layer is not used for physical inference.

## 5. Population test (primary endpoint)

- Per object T = mean over visit pairs with lag in (3, 5] h of min(z^2, 16), z^2 = (f_i - f_j)^2 / V_ij. Object needs >= 1 such pair.
- Effect D = mean over objects of (T_observed - mean T of the matched constant injections of the same object).
  Matched injections: up to 12 parallel tracks in the same exposures, constant flux equal to the object's measured mean, position error
  drawn from the object's track covariance, re-centroiding and refitting, same gates.
- p (one-sided): 10,000 synthetic catalogues, each drawing one matched injection per object. 95 % interval: bootstrap over objects
  (10,000), repeated with resampling of sky blocks (0.25 deg in RA) and of start days.
- Fixed sensitivity set: no truncation; top 1 % contributors removed; originally kept objects only; visits with >= 2 exposures only;
  both visits originally reported vs at least one not; A and B separately; lag windows (0,2], (2,3], (5,9], (9,13], (13,18] (descriptive).
- Physical scale: S2 = mean[(f_i - f_j)^2 - V_ij] / F^2 per object, F the GLS mean flux; objects with F/sigma_F > 15 only. Negative values kept.

## 6. Individual objects

- Q = min_mu (f - mu)' C^-1 (f - mu), at least 3 accepted visits. Otherwise p = 1 in the family and "NA" in the table.
- Null distribution: 100,000 constant-flux simulations per object. Standardised visit residuals are resampled from the matched-injection
  pool (all objects; classes by accepted exposures per visit 1, 2, 3, >=4 and by flux: VIS < 25.25, 25.25-25.9, > 25.9; Gaussian
  smoothing 0.3), scaled with the object's own covariance.
  p = (1 + #{Q_sim >= Q_obs}) / 100,001. Fixed number of simulations.
- BH at 5 % over the 428 A-primary objects; BY as the conservative check. B-extension as a separate family.
- Robustness of BH-selected objects, all pre-specified:
  R1 p < 0.01 with leave-one-visit-out positions; R2 aperture method: chi2 p < 0.05 for constant flux and same sign of the main contrast;
  R3 p < 0.01 after deleting the single most deviant exposure; R4 the main contrast exceeds 4x the static flux difference under the target;
  R5 constant-velocity positions p < 0.01; R6 image inspection finds no artefact.
  Class "robust" needs all; "needs review" if R1-R6 are incomplete; "contaminated" if R4 or R6 fails.
- Amplitudes are quoted as posterior ranges of a two-state fit, never as max - min of noisy points.

## 7. P1-417

- Track from the four v2 positions. Predictions and covariances for 66306 and 66308; hold-out prediction of visit 66305.
- Primary contrast fixed in advance: 66305 (all accepted exposures) versus 66308 (all accepted exposures), in flux.
  Report D = f(66308) - f(66305), ratio r = f(66308)/f(66305) with a profile-likelihood interval, position errors propagated by
  injecting constant sources whose true tracks are drawn from the track covariance and measuring them at the refitted track.
- Verdict wording: "large fade supported" if the 95 % upper limit of r < 0.5 and the constant injections reach the observed contrast in < 0.1 %;
  "fade visible, size unclear" if constant flux is rejected at p < 0.01 but the limit is not met; "constant flux still compatible" if p >= 0.01;
  "insufficient" if fewer than 2 accepted exposures in either visit.
- Selected because of an outside hint: no discovery p-value is claimed.

## 8. Detectability

Injected light curves (sinusoid, unequal double-peak, narrow minimum, single drop), ranges 0-1.75 mag, photometric repeat times 2-32 h, random phase,
integrated over the real shutter intervals, at the flux level with the per-object covariance and validated at pixel level on a subset.
Report the recovery fraction of the Section 6 test at the BH threshold with binomial intervals, and the false-positive rate at range 0.

## 9. Selection

The Phase 1 search needed >= 3 stack detections. Its efficiency is modelled as a logistic function of the visit S/N (50 % at the published
50 % depth of VIS 26.49). The constant-flux null is repeated conditional on (a) >= 3 detections and (b) the exact detected/undetected pattern.
Differences are reported as the sensitivity range. Statements refer to the selected sample only.

## 10. State of development at the freeze

- Development controls: 60 `dev` fields, 720 empty tracks, 3 injected magnitudes each (24.5, 25.5, 26.3). Exposure-level pull standard deviation
  1.00 (6,702 exposures), no 4-sigma event. Gates `info_min` and `partial_scale` were set from exposures with partly masked cores (3-4 %).
- Pilots measured: P1-112 (nominal chi2 p = 0.0008 over nine visits) and P1-338 (p = 0.08). Both stay outside every family.
- Aggregate astrometric check of 60 PRIMARY objects: mean centroid offset < 1 mas in RA, Dec, along and across track. No flux was printed.
- PSF fluxes of the two pilots are about 5 % below their aperture fluxes, a constant factor (PSF shape of faint red sources). It cancels in relative photometry
  and is a reason not to quote absolute magnitudes better than about 0.1 mag.

## 11. Stop rules and order

Holdout controls, then all targets, then matched injections, tests in Section 5-9. Periods are explored only for robust objects with >= 6 visits.
Any later change is logged in `changes.md` and labelled exploratory; the original outcome stays in the report.
