# P1-574 • joint fits and archival search, 1999–2015

**[STAT] No additional epoch passes the registered checks.** The nominal 2010 measurement is consistent with the other epochs. Keep A as the adopted orbit. Use C for conditional archive predictions. No 2004 positions entered any fit. No catalogue, identity or submission change.

## Dynamics

[CALC] Same archived error model as the previous refit. A uses DES 2016/18, Subaru 2020 and Euclid plus exploratory DECam 2023. B adds the five ITF observations (F1), C adds the 2010 normal point with 0.126″ uncertainty, D adds the two 2017 CFHT positions. These are nested, correlated solutions. The 2010 and 2017 positions were identified with prior orbit guidance. The model conditions on the linkage and assumes no extra inter-epoch systematics.

| Fit | χ² / dof | a (AU) | e | i (°) | Sep 12 2004 major 1σ | Separation from prior exploratory position |
|---|---:|---:|---:|---:|---:|---:|
| A | 16.483 / 34 | 43.07665 ± .00627 | .037704 | .506407 | 1.682″ | .453″ |
| B | 19.907 / 44 | 43.07987 ± .00463 | .037746 | .506379 | 1.415″ | .360″ |
| C | 20.971 / 46 | 43.08006 ± .00461 | .037721 | .506412 | .403″ | .456″ |
| D | 23.058 / 50 | 43.08151 ± .00392 | .037732 | .506428 | .381″ | .359″ |

A reproduces archived χ² within 1e−8. [Fit data](results/fits.json) include residuals in arcsec, six elements (a, e, i, Ω, ω, M in AU and degrees as applicable), linearized covariance and barycentric equatorial states in AU and AU/day. Elements are heliocentric osculating, J2000 ecliptic, JD 2460309.2563698767 TDB. [Three-day CFHT ephemerides](results/ephemeris.csv) include conditional axes without an external WCS floor. QA corrected angular wrapping before covariance differencing at MJD 56303 for A and B. The C search center is unchanged.

![Predicted uncertainties and September geometry](results/comparison.png)

[CALC] In 13 [D leave-one-group-out fits](results/holdout.csv), the largest individual axis discrepancy divided by marginal prediction plus measurement uncertainty is 1.43 (2019). Without 2010, the prediction differs by 0.180″ from the normal point, Δχ²=0.411. Without either CFHT 2017 night the corresponding maximum offsets are 0.184″ and 0.145″. Euclid and DECam 2023 were separately omitted. The nominal Euclid line of sight remains a coordinate basis. Subaru 2020 nights share covariance, so marginal ratios are diagnostics. Differences of minimized χ² include the correlation model. These checks cannot establish the reality of a peak on their own.

## 2004 revisited

[OBS] Reapply the previous fixed extraction to all six r images at each solution, without shifting to the known feature. [Measurements](results/measure04.txt) label the solutions as “floor” for compatibility with the previous code. The exploratory comparison point in the figure is the pre-existing Sep 12 offset applied to the older A+2010 fit (without H200024). The [three-night offsets](results/2004.txt) are east and north in arcsec, followed by minor and major 1σ. See [predictions](results/predictions04.json) and [images](results/fields.png).

| Fit | Jul 14 | Sep 12 | Sep 14 | Joint S/N | Upper rank |
|---|---:|---:|---:|---:|---:|
| A | 0.91 | 5.72 | 0.98 | 5.44 | 5.10% |
| B | 5.31 | 7.91 | 4.82 | 10.59 | 2.85% |
| C | 1.19 | 5.65 | 0.93 | 5.47 | 5.05% |
| D | 1.85 | 6.49 | 1.63 | 6.72 | 3.95% |

[STAT] B has the strongest raw response, yet 56/2,000 translated tracks match or exceed it. No solution passes the 1% rank gate. The primary C prediction comes closer to the old feature than the previous A+2010 prediction (0.46″ versus 0.76″). Against A alone, C gains precision with almost no change in separation. Selecting B by the image result would introduce selection bias.

## Archive coverage

[CALC] Annual CADC CFHT/SUBARU footprint sweeps in 61-day windows and NOIRLab pointing boxes, 20 s minimum. ESO spherical queries returned HTTP 400 (geography error), replaced for all 17 years by RA/Dec boxes on the ESO raw TAP service. [Original query records](results/queries.json), [ESO replacement queries](results/boxes.json), [coarse matches](results/candidates.csv). CADC distances are distances outside the convex footprint, while ESO and NOIRLab distances are to the pointing center. Coarse rows include duplicate processing versions, chip gaps and instruments too small to reach the track. Ground-site parallax is covered by coarse margins. Exact pixel predictions use the correct observatory. No optical Subaru match in this CADC search. Direct SMOKA access failed (upstream connection error at smoka.nao.ac.jp, including /status/obslog/SUP_2010.txt). Suprime-Cam coverage remains incomplete. No ESO optical lead selected. VIRCAM and WIRCam infrared visits, including short CFHT J/Ks in 2011, were not pixel-tested. No all-sky completeness claim.

[OBS] 33 MegaPrime processed candidates include 8 prior 2004 and 5 prior 2010 visits. Tested the other 20. Three 2010 boundary visits failed Gaia coverage or star count. 48 unique DECam griz header checks (≥30 s) yielded 19 on-chip visits, 10 near misses within the header margin and 19 without a nearby chip. [Chip records](results/chips.json). Of 39 attempted images 31 passed initial astrometric and calibration cuts. Subsequent checks invalidated several edge measurements. See [CFHT losses](results/cfht-rejects.json), [DECam losses](results/decam-rejects.json), [CFHT visits](results/cfht-photo.json) and [DECam visits](results/decam-photo.json). Two DECam frames had only two matched stars. No independent DQ masks in this reduction.

## Fixed tests and diagnostic reductions

[OBS] Matched forced photometry in each band, normalized by robust filtered image noise. Flux scale from local Gaia-matched stars using DR10 apertures. Combine by expected S/N per unit common r flux. Require 7 jointly, two groups at 3, plus-one translated rank below 1%, and static, motion and flux consistency. Earlier tests or known positions exist for several visits. No automatic classification. No season passes the numerical criteria so no motion claim can follow. For a lone exposure there is no second group.

| Instrument and year | Initial frames | C joint S/N | Upper rank | Matched template diagnostic |
|---|---:|---:|---:|---|
| CFHT 2003 | 9 | invalid | only 61 controls | 2.21 after edge cuts |
| CFHT 2006 | 2 | 8.69 compromised | 4.89% | 2.78 in the long frame alone |
| CFHT 2014 | 3 | 4.88 | 7.43% | 3.09 |
| DECam 2012 | 10 | 4.13 | 3.40% | 2.48 |
| DECam 2013 | 4 | 2.77 | 12.61% | 1.32 |
| DECam 2014 | 1 | 2.13 | 3.50% | 1.64 |
| DECam 2015 | 2 | 5.61 | 3.26% | 2.94 |

[STAT] Background residuals are heavy tailed. Ranks are conditional, not global probabilities. The 2012 Nov 16 z template gives S/N 6.22 and the 2015 r template gives 3.22. DR10 may include DECam visits themselves, so subtraction can attenuate genuine signal. Neither a positive template nor a low residual alone settles stationarity. CFHT 2014 spans only about three minutes, insufficient for a reliable motion test here.

### Detector and shape checks (post hoc)

[OBS] 2003 Sep 27 edge pixels give near-zero or wildly varying local noise. Nov 22 backgrounds break the original sky model (apparent S/N above 140). With a local plane those two readings fall to 1.59 and 2.99. The original season S/N 50.29 and injection rates are unusable. In 2006 the Aug 19 footprint misses after Gaia correction. Aug 21 is only 37 pixels from an edge with local plane residual noise 5.91 times the median. Discard its A3 S/N 40.28 and the corresponding 20.67 combination despite passing a simpler patch test. These failures are preserved in the logs.

[OBS] 862954p on Aug 20 has 23 Gaia matches (LOO 0.062″). The previous solution had no shift correction and an implausible matched zero point 27.79 versus 32.48 here. A native pixel 32 noise scales above sky biases the fixed S/N. On a consistent local-plane estimator, masking it changes 9.76 to 4.77. The separate wider feature is displaced (−0.48, −0.39)″, width 0.78 times the stellar estimate. Adding a 0.25″ floor gives a conditional distance 1.56 from C. Later i imaging is blank at that fitted position (S/N −0.77 to −0.97). [Native checks](results/robust.txt) and [offset checks](results/offset.txt). [HYP] A transient or moving source remains possible. A single contaminated exposure cannot identify it.

![2006 outlier and 2014 checks](results/diagnostics.png)

### Sensitivity

[CALC] [CFHT](results/cfht-summary.txt) and [DECam](results/decam-summary.txt) give linear-filter tests, including lost counts by joint or group gate. For each of 2,000 paired translations use empirical stellar response averaged along predicted trails. Remove incomplete sites. [A3](results/template.txt) separately adds empirical stars to actual stamps at r=24.36 and 23.95, with fixed extraction, no extra shot noise and no recalibration, and subtracts DR10 fluxes matched to common Gaussian resolution. The residual background includes static objects. Counts are gate passes in the order no injection, faint, bright. At r=24.36, only 5/2,000, 10/1,144 and 15/1,126 pass in DECam 2012, 2013 and 2015 respectively. In CFHT 2014, 94/1,952 pass against 89 already passing without injection. Such weak discrimination cannot exclude a real object. The edge-contaminated seasons do not supply reliable completeness estimates.

## Reproduction

[Protocol](PROTOCOL.md) frozen at 503fdb4 on 276a17f. CFHT and DECam lists frozen at ee347cf and df9d2f3. Exploratory A3 logged at a97c912. Run from this directory with the prior 2004 cache in /tmp/check04 including DE440s (hash asserted), Python 3.12, NumPy, Astropy, jplephem, SciPy, matplotlib, SEP and requests. WORK defaults to /tmp/early574. The 2019 helper copies archived dynamics there. Use a fresh cache for complete retrieval. Committed config files are the selections of record. Re-running the plans can replace them if archive offerings change.

    export OPENBLAS_NUM_THREADS=1
    python code/fit.py
    python code/eph.py
    python code/search.py
    python code/search.py --box
    python code/select.py
    python code/chips.py
    python code/plan.py
    python code/decplan.py
    for instrument in cfht decam; do
        python code/download.py "$instrument"
        python code/measure.py "$instrument"
        python code/stats.py "$instrument"
    done
    python code/robust.py
    python code/offset.py
    python code/template.py
    python code/check04.py
    python code/plot.py

See [CFHT inputs](results/cfht-files.json) and [DECam inputs](results/decam-files.json). The offset diagnostic uses the rounded robust centroid. check04 reuses the fixed part of the preceding study. No archived scripts run in place.
