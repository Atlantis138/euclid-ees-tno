# P1-574 candidate • CFHT 2010 audit (R-08)

[CALC] The old search sampled the wrong sky. Keep 2010 out of the orbit pending independent validation.

## Frozen retrospective result
[OBS] In archive/euclid-ees/subaru/des/results/cfht, header-2010 and large-2010 scan.json cover 113/113 nominal grid points on one night. Peak S/N was 1.12 and 1.56. The former peak, offset (−1.58, −0.18) arcsec from prediction, supplied difference-2010/measurements.json. Its difference S/N −0.47 used four frames without 1257740p. Neither that statistic nor the zero-count revisit measures central flux. The large calibration.json includes two stellar solutions around 25.5–25.85 mag against 32.37 in the headers. All shifts were zero.
[CALC] With r−i=0.25, depth 24.843 or 24.615 implies 5 × 10^(0.4 × (depth − r)), respectively 9.02/7.80 or 7.33/6.32 at r=24.20/24.36. Nominal tension, unresolved by the frozen rule. Zero two-night injection trials were eligible. No empirical ≥95% recovery established.

## Post-hoc diagnostics A1–A3
[OBS] CADC 10BC22 i.MP9702, 5 November 2010 UTC. Reproduce here with python fetch.py then python check.py (NumPy, SciPy, SEP, Astropy, Matplotlib and curl). Compare manifest.json and results.txt. Use archived large crop coordinates and header-2010 Legacy catalogue. FITS warns about RADECSYS and MJD/DATE inconsistency. Times and nominal predictions are from the archived DES joint ephemeris, without fresh propagation.
[CALC] All translation fits failed. Affine corrections below use detector pixels and approximate 0.187 arcsec/pixel. LOO is median leave-one-star-out residual conditional on selected matches. ZP is a matched-filter calibration.

|Product|Stars|Shift ″|LOO ″|ZP|Header S/N|Corrected S/N|
|---|---:|---:|---:|---:|---:|---:|
|1257738p|20|26.18|0.087|32.12|0.49|5.25|
|1257739p|21|25.84|0.077|32.04|0.76|5.11|
|1257740p|24|25.78|0.073|32.06|−0.80|4.78|
|1257741p|20|26.18|0.077|32.06|−0.34|4.53|
|1257744p|11|16.40|0.073|31.99|52.85|114.30 invalid|

[CALC] The A2 five-frame combination (18.36 → 48.82) is invalid. CCD18 places the corrected center only 3.93 pixels from an edge. A3 uses four CCD26 frames, identical filtering and weights for both positions. Joint S/N 0.06 → 9.84 against expected 6.49, i ≈ 23.66 (r equivalent 23.91). In 23 minutes centroid displacement (−0.58,−0.16) arcsec compares with predicted (−0.70,−0.30). Nearest archived catalogue entry ≥6.98 arcsec away.

![Detector orientation, prediction circled, shared scale −3 to 6](comparison.png)

[STAT] 168 translated positions give median 0.09, robust scale 0.89 and maximum 13.45. Field sources remain. No global significance follows. [HYP] Plausible single-night counterpart. A faint static blend remains possible. Independently verify with another astrometric catalogue, a deeper static template, time splits and injections before considering astrometry. No O-02 upgrade.
