# P1-574 • CFHT 2010 follow-up

[STAT] A moving counterpart is plausible. Gaia reproduces the correction and later imaging disfavors a persistent source of the same brightness. These checks reuse the 2010 photons. Keep this single night outside the adopted fit.

## Scope and reproducibility

[Protocol](PROTOCOL.md) frozen at 8f1ae5a, following the [original audit](../2026-12-12-p1574-cfht2010/REPORT.md). A1 at b4bfa95 is exploratory. Run from here with Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Astropy 8.0.3, SEP 1.4.1, Matplotlib 3.10.8 and curl. Set WORK to a scratch directory. Run `python code/get.py` then `python code/test.py > results/log.txt`. Compare [input hashes and URLs](results/manifest.json) and [numerical record](results/log.txt). Use a fresh cache for new downloads. VizieR failed and the initial parallel fetch encountered HTTP 429/404. ESA Gaia TAP supplied a valid CSV. Alternate AIP returned HTML. Reused all five CADC files after verifying exact previous SHA-256 values.

## Fixed predictions on 5 November 2010

[CALC] Propagate Gaia DR3 proper motions from 2016.0 (no annual parallax correction), match SEP stars and fit detector affine offsets locally. Residuals are median leave-one-out distances conditional on matching. Legacy DR10 still supplies stellar fluxes. Gaia and Legacy reference frames may share systematics. Prediction and time come from the archived large-crop ephemeris. FITS warns about DATE-OBS versus MJD-OBS and deprecated RADECSYS. No orbit propagation or timing revision here.

| Exposure | Gaia stars | Residual ″ | Difference from Legacy solution ″ | Forced S/N |
|---|---:|---:|---:|---:|
|1257738p|15|0.053|0.064|5.43|
|1257739p|16|0.044|0.054|5.34|
|1257740p|18|0.049|0.057|5.05|
|1257741p|16|0.033|0.066|4.95|
|1257744p|7|0.014|0.060|excluded, 4.14 pixels from edge|

[OBS] All usable frames pass the stellar checks. Fixed-position joint S/N 10.39, halves 7.61 and 7.08, i ≈ 23.60. Fitted centroids move (−0.583, −0.166)″ versus predicted (−0.700, −0.299)″ over 23 minutes. The Dec displacement is smaller and the RA residuals are systematically positive (0.08–0.19″). Treat these as diagnostics pending timing and astrometric error checks.

## Persistent background

[OBS] Legacy DR10 DECam coadds postdate CFHT 2010. Matched filters calibrated on 19–26 stars per band, with scatter from 1,000 translated sky sites. Coverage is finite around the source. Nearest 5σ SEP detection is >11″ away. Across four predictions and the mean centroid, maximum S/N and conservative magnitude bound (largest nonnegative flux plus three robust noise scales) are

| Band | Max S/N | Bound (mag) |
|---|---:|---:|
| i | 1.75 | 24.12 |
| r | 2.39 | 24.55 |
| z | 0.60 | 24.01 |

[STAT] The registered i check passes. A constant i=23.66 point source is disfavored. Positive i and r residuals leave room for a fainter blend. The i bound allows about 65% of the reference flux. These overlapping samples are correlated. No claim against variability or a one-night transient.

![Matched images centered on the mean centroid, 1 arcsec circles, and gate recovery](results/checks.png)

## Conditional sensitivity

[CALC] Matched response of a median empirical stellar PSF with ten substeps of predicted trailing, on the actual translated backgrounds. Reuse identical locations in every magnitude bin. Fixed sky subtraction, stellar calibration, no additional source shot noise. Primary linear filter calculation and A1 pixel-stamp addition give identical counts. All sites clear the detector edge.

| Injected i | Pass / 1,000 | Joint S/N <7 | Joint passes but a half <3 |
|---|---:|---:|---:|
| None | 15 | 983 | 2 |
| 23.66 | 954 | 45 | 1 |
| 23.95 | 596 | 403 | 1 |
| 24.11 | 252 | 743 | 5 |
| 24.50 | 65 | 926 | 9 |
| 25.00 | 32 | 960 | 8 |

[STAT] Only i=23.66 reaches the 95% point-estimate criterion, narrowly. Fifteen controls already pass, including 11 with joint S/N at least the target value. Crowding and overlapping random positions limit interpretation. The fractions measure passing the fixed gates, including blends, without a blind search or an independent night.

## A1 • exploratory motion comparison

[CALC] Maximizing S/N with equal translation freedom gives 11.15 moving and 9.96 stationary (difference 1.19). At i=23.66, 797/1,000 stationary injections pass the fixed gates, so those gates alone have poor motion discrimination. The observed difference is reached by 12 stationary, 821 moving and 21 no-injection trials out of 1,000 each. Requiring both gates and difference leaves 11, 797 and 6 respectively. Stationary injections assume constant flux at the mean predicted location plus random field offset.

[STAT] Motion is favored in this diagnostic. These are conditional frequencies after inspection, with shared background structure and no correction for prior searches. They cannot supply a global false-alarm probability or establish a multi-epoch association.
