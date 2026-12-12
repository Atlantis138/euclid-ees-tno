# P1-583 | Euclid VIS exposure audit

12 Dec 2026. Protocol b8e2230, diagnostic amendment 3d4d053. The candidate remains unconfirmed. No new survey grade or adopted distance.

## What the images add

[OBS] Of 113 nearby EES VIS exposures, 33 include the linear prediction in the inventory polygon. FITS WCS places 31 on silicon. Both 66344 sequence 2 frames miss by 12–13 arcsec. The original 25 pixel margin also classed several near-edge positions as off detector. The archived original three groups still supply just three clean long measurements under the old selection. The older survey skipped short frames below stack S/N 40 and searched DET only in linked groups.

[OBS] The new forced search found the following leads. Hours from JD 2460309.289703958 UTC. S = 89.52 s, L = 560.52 s. Listed measurements require zero bad pixels in the centroid 5x5, zero SEP window flag, >25 px margin and fixed aperture S/N >=5. This conservative diagnostic subset was specified after seeing the exposure table. All offsets are <0.5 arcsec.

|Group|Hours|Clean frames|Fixed S/N|Interpretation|
|---|---|---|---|---|
|66335|0.027|1S|8.66|First clean single exposure here|
|66338|3.468–4.066|0S 1S 2L 2S|8.75–24.00|Original group|
|66341|7.507–7.806|1S 2L 2S|7.17–20.37|Additional multi-frame epoch|
|66344|10.948–11.247|0S 1L 1S|6.92–21.94|Additional multi-frame epoch|
|66345|12.611–12.791|2L 2S|6.36–19.57|Original group|
|66347|15.405|3L|22.91|Single lead only|

66342 3L has S/N 28.06 but five flagged pixels and SEP flag 32. Do not use. Relaxing margin and SEP flags adds 66335 0S, 66341 0S and 66345 3L. No core-masked centroid enters either fit. Every long and short exposure uses its own UTC midpoint plus 9.3 s. No stack positions are fitted. These frames overlap the original image data and are not independent nights.

![Native detector images, 17 pixels across. Circles mark linear predictions rounded to pixels.](results/stamps.png)

## Exploratory tests

[CALC] Generalized least squares in the tangent plane fits free position and velocity plus apparent acceleration away from the GCRS Sun. Per-axis T-06 with rounded aperture S/N and 10 mas common per group. No DECam input. k = 0.003285 ± 0.000607 arcsec/h², formal 5.41 sigma. T-04 implies observer distance 32.45 AU (27.39–39.81 by inverting k ± sigma). The DECam hypothesis 34.433 AU differs by 0.31 formal sigma in curvature. No orbital elements inferred.

![Anti-solar residual after subtracting the tangent at hour 7](results/curve.png)

[CALC] Increasing common noise to 20 mas gives 3.71 sigma and 33.0 AU. Excluding 66347 gives 3.07 sigma and 36.38 AU. Original groups only including shorts give 2.13 sigma. Short only gives 2.42 sigma. Relaxed 17-point fit gives 31.74 AU. Numeric group labels in fits.txt mean omit that group. Formal chi-square 2.48/23 is unusually small. The adopted survey error scale may be conservative, and windowing near a predicted position could correlate residuals. No rescaling. FITS WCS has not been independently tied to a local reference grid. Systematics and selection limit these post-hoc estimates. Recalibrate before precision orbit work.

[OBS/STAT] Before candidate photometry the same extraction recovered all six sampled frames of 2013 SE106 and 2015 RN280 at previously measured locations within 0.017 arcsec. This checks extraction, not completeness. Among 3616 random local comparison apertures 9 reached S/N 5. All 3616 ideal Gaussian injections at nominal S/N 10 passed the loose aperture and centroid test (median per-frame offsets 0.075–0.086 pixel). These unmasked controls include field sources, may overlap, and omit source shot noise, trails and true PSF variation. No global false alarm estimate. Two new groups meet the multi-frame lead rule. No formal adoption.

## Reproduction

Use this directory and Python with numpy, requests, matplotlib, astropy, sep. Run python code/scan.py, then code/fetch.py control, code/measure.py control, code/fetch.py, code/measure.py, code/test.py and code/manifest.py. Set WORK to an empty cache. Source: ESA Euclid DR1 calibrated VIS DET products via NASA/IPAC IRSA S3. Input inventory at fa6f7e9. Layout and measurement adapted from archive/euclid-ees/pipeline/16_single.py. The first development probe conflated long and short IDs and read an incorrect stride. It was discarded before measurement. URLs in coverage.json and control.json. Manifest keys encode exposure, zero-based extension index after primary, byte offset within extension including header, and length. Uses a template quadrant layout mapped by three header anchors, then actual WCS for nearest quadrants. Not an exhaustive scan of every HDU. loc.json lists signed edge distance, quadrant index, x,y and SCI name. vis.csv includes failed or masked measurements for diagnosis only. East and north are arcsec relative to the linear prediction, not orbit residuals. Use forced for fixed S/N and snr for recentered S/N.
