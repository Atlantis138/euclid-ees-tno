# P1-574 CFHT 2010 retrospective audit (R-08)
Frozen 2026-12-12T09:08:16+00:00 against fa6f7e918a03a05d7dba1f333d1fb0492f3988b6. Already seen project summaries including R-08 (five frames, nominal depth, header calibration, null), file names and status.
Under G-01–13 and O-02/O-09 audit all archived Subaru validation and DES CFHT 2010 i results and producing code. Cross-check products, positions, noise, flux scale, independent groups and any existing controls. Convert nominal limits to expected S/N by flux ratios using config and archived colours, compare to 5 and O-02. Check external calibration availability if missing. No new peak selection or classification.
Require independent local stellar calibration, coverage of adopted prediction and at least 95% empirical recovery under O-02 at both reference magnitudes for strong tension. Otherwise unresolved, flag nominal tension if expected joint S/N reaches 7. No exclusion, orbit update or new detection.

## Amendment A1 2026-12-12T09:09:16+00:00
After seeing archived scans, discrepant stellar zero points and zero shifts, and retrieving one SODA file (only SIMPLE signature inspected), add a post-hoc diagnostic. Fetch same five 140 arcsec cuts. On target chips match Legacy point sources (i flux 3–240 nmgy) to SEP peaks within 30 arcsec by modal 1 arcsec translation, refine by median within 1.5 arcsec twice. Require ≥5 matches and radial median residual <0.5 arcsec for diagnostic use. Measure Gaussian matched flux with median stellar seeing and stellar zero point, noise from MAD across chip. Compare uncorrected and corrected fixed nominal positions, inverse variance combine. No blind significance or upgrade. No O-02 recovery test.

## A2 2026-12-12T09:10:01+00:00
All A1 translations failed (median residual 0.57–1.05 arcsec, large common offsets). Before target photometry, test field distortion with affine fits to A1 pairs. Rematch at 1.0 then 0.6 arcsec. Apply same gate using leave-one-out median residual. Report all failures. Same photometry, check translated blanks on a 5 arcsec lattice within ±30 arcsec around prediction excluding center. Diagnostic only.

## A3 2026-12-12T09:10:36+00:00
A2 returned S/N 4.5–5.3 on four, 114 on last (corrected x=3.93 pixels from edge). Preserve A2 but reject positions within 4 Gaussian sigma + 2 pixels of boundary as in archived imaging. For remaining frames fit Gaussian centroids within ±1 arcsec of predictions with constant background, compare measured displacement to prediction and stationary case, check nearest catalog entry. Post hoc only.
