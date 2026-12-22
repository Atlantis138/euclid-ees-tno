# P1-599 | Archival search and conditional orbit tests

22 December 2026 UTC · [Protocol and amendments](PROTOCOL.md) · [Reproduction](REPRODUCE.md) · [Request log and hashes](results/MANIFEST.json) · [Checks](results/checks.json)

**[STAT] Retain P1-599 as an unconfirmed grade B survey candidate.** There is a compelling moving source in one night of Subaru data, 2019 October 2. Its association with Euclid is plausible. A single point in August 2017 is interesting but was selected retrospectively. The independent November 2019 test failed. The current evidence does not justify reporting a secure multi-year orbit. Phase 2 stays doubtful under E-07. No communications, publication or astrometric submission.

**[STAT] The most promising working orbit has a ≈47.67 au, e ≈0.134 and i ≈1.173°.** The older and later DECam peaks align on this branch. After removing one duplicate exposure, 77 of 97 recent images have positive scores. The three-season maximum of 5.85 missed the threshold of 7. [Retrospective evidence](#a-distinct-stronger-branch-after-adding-the-tentative-2017-position) · [Season stacks](results/seasons.png) · [Conditional orbit](results/offsetfit.json)

**[CALC] If the October association is right**, the no-DECam fit gives a heliocentric semimajor axis of 48.50 ± 2.18 au. Adding the selected 2017 source would give 47.30 ± 1.14 au. These are local uncertainties conditional on identity and weighting. They omit the risk of linking unrelated objects. The label on each residual file indicates the earliest included year.

| Product | Contents |
|---|---|
| [October evidence](results/T+0_69.png) | Matched positions and opposite-time sky at the same positions |
| [November holdout](results/november.png) | Original fixed point, ellipse search and post-hoc alternatives |
| [2017 comparison](results/coincidence.png) | Single R2 detection and adjacent DES visits versus stationary sky |
| [October + VIS](results/residuals2019.csv) · [Provisional 2017 + October + VIS](results/residuals2017.csv) | UTC, ICRF degrees and computed minus observed coordinates in arcsec |
| [Numerical solutions](results/orbits.json) · [Omissions](results/omission.json) | States, covariances, sensitivity to P5 and astrometric floors |

![Orbit families and search coverage](results/survey.png)

## What was frozen

[OBS] Base defc15a. The first search plan was d034d35. The 2019 split and numerical criteria were recorded at 5745b7c and ab4f425 before the large cutouts. The first numerical list was 4dfb0db. The November prediction and controls were locked at f1049ba before the target request. The first two October fields were used to pick the one November test while other fields were still downloading. The remainder produced no higher qualifying candidate. The October single-night adaptation cannot meet the former three-night training standard.

[OBS] The negative November test was preserved at 1600294. The 2017 diagnostic was selected at 70fd390 after examining the older DECam profile and numerical HSC scores. The conditional solution and seasonal validation decisions were locked at 3e07945 and 775b81d. The additional joint diagnostic at fd79615 used a new conditioning assumption after failures. These distinctions matter when interpreting every peak below.

## Euclid and near-simultaneous DECam

[OBS] Four VIS stack magnitudes are 24.597, 24.503, 24.768 and 24.713. Their median is 24.655. The website uses 24.71 and Phase 2 quotes 24.65. The ten accepted long DET measurements span visits 66338, 66341, 66344 and 66347. Use exposure start plus half duration plus 9.3 s and the Euclid observer. No stack astrometry or NISP motion enters the orbit fits.

[CALC] T-06 plus reference uncertainty reproduces the archived short arc (χ² 8.19 for 15 dof, k = 0.002047 ± 0.000693 arcsec per hour squared). Adding a shared 10 mas term per visit gives k = 0.002008 ± 0.001002. The reciprocal distance associated with a noisy curvature estimate is unstable. At zero line-of-sight velocity the physical VIS-only profile gives 54.26 au with local error 27.08 au. The grid retains 1,786 bound states over sampled ranges 16–55 au within Δχ² 25. This is a profile grid with discrete range and speed steps, without a population prior. Its extrema are not confidence limits. [Grid](results/family.json)

[OBS] Detector sections were retrieved from IRSA, with masks, errors and WCS. Known controls P1-570 and P1-592 had offsets within 0.014″ per coordinate. Eight clean direct remeasurements in the used visits differ from reference-corrected positions by 8.7 and 7.7 mas RMS. The earlier visit 66335 contributes one clean long detection at S/N 15.32. The other available long detection has six bad central pixels. The two-position gate failed. The short frames are excluded. A local repeat-source check of the good long exposure used seven matches and gave +0.6 and −5.4 mas relative offsets. The local reference comparison lacks enough repeated epochs on the control strips for an absolute calibration. The direct nine-point curvature fit near 41.75 au is a sensitivity check only. [VIS image](results/vis.png) · [Detection and loss rows](results/vis.json) · [Local offsets](results/localvis.json) · [Audit](results/audit.json)

[OBS] The archived P5 entry is S/N 5.8 at 41.106 au and reports a 0.02 blank fraction. Re-extracting eight actual r+i InstCal exposures at 2023 December 31 01:32:27.748 UTC gives fixed 5.52, early/late 3.98/4.38 and r/i 4.40/3.98. The local maximum 5.58 is displaced by −0.05″ east and +0.10″ north. The nearby filtered-pixel exceedance fraction is 0.015, with correlated pixels. P1-570 gives 11.44. Ten clean VIS apertures at the stationary P5 position sum to 0.23 in the normalized aperture statistic. Supplemental r, z and g at the zero-velocity P5-conditional prediction give 0.36, 3.52 and 0.27. None passes. The real SE106 control scores only 2.11, 8.18 and 3.14 there, with heavy comparison tails. These shallow checks have limited power. [P5 image](results/p5.png) · [Statistics](results/p5.json) · [Supplement](results/aux_target.json)

[CALC] Including P5 at 0.2″ or 0.5″ gives 41.112 ± 0.148 or 41.116 ± 0.370 au at fixed zero radial component. P5 steered the October field choices. Its later positional agreement cannot be counted as a blind test, even when omitted from a fit.

## Subaru on October 2

[OBS] The index and 2019 header scans led to HSCLA la2020 R warps. Two temporal groups lie on either side of 08 UTC. HSC DATE-AVG was converted from TAI. The Horizons control 2013 SE106 gives scores 35.04 in R and 32.71 in g, within 0.09″ of the tabulated positions. Its measured R ≈23.54 is brighter than the target-specific interval. The control tests detection and registration, not the target magnitude prior. [Controls](results/validation.json) · [R](results/SER_0.png) · [g](results/SEG_0.png)

[CALC] Nine overlapping square requests sample the conditional family from −2.2 to +2.2 km/s. Their 229 warp cutouts include repeated visits. Summed two-block coverage at the nominal rate is 144.3 square arcmin before removing overlap. Valid pixels require science and positive finite variance and mask acceptance. The search uses a difference of Gaussians, an inverse-variance temporal mean, robust noise normalization, five speed factors 0.94–1.06, spatial steps 0.336″ and six control rotations. Signals in both blocks and both interleaved halves were required. The halves share sky templates. The same pixel can affect more than one track. The search does not exhaust the bound VIS family or include all velocity directions.

[STAT] There were 227 numerical proposals and 1,246 across the six rotations. Six real-direction proposals passed the two-block PSF-width and combined flux tests, four admitted formal bound fits. Three of those four sit on bright stationary structure. T+0_112, for example, admits χ² 31.76 but fails the [sky check](results/T+0_112.png). The real-direction source T+0_69 survives the visual and flux checks. A supplemental uniform screen requiring both individual fluxes in range and opposite-time flux below 75% of the fitted source in each block retained this source and no rotations. This screen is descriptive. Six rotations, shared images and real trans-Neptunian interlopers preclude a global false-link probability. [Scorecard](results/scorecard.json)

[OBS] At 06:53:12.958 and 11:07:52.613 UTC the two measured centers are (8.56422535°, +3.79538152°) and (8.56086134°, +3.79394609°), from 4 and 14 usable frames. Their separation is about 13.1″. The same coordinates at opposite times lack the corresponding sources. The inferred rate is (−2.847, −1.218) arcsec/h east and north. Scores are 17.35 jointly, 8.98 and 15.53 by block, 11.37 and 12.07 by interleaved halves. Approximate Gaussian R2 magnitudes are 24.71 and 24.40, jointly 24.41. The stellar width ratios are 1.23 and 1.41. The selected peak is not the highest raw score. [Photometry](results/photT+0.json) · [Fits](results/fitsT+0.json)

![Early, late and combined raw, opposite-time and difference images](results/T+0_69.png)

[STAT] At R = 24.655, 25.155 and 25.655, the blind numerical proposal search recovered 29, 28 and 20 of 30 ideal Gaussian sources per level within 0.6″, injected before filtering and sky subtraction. None coincided with a pre-existing proposal. Efficiency is conditional on the sampled central field, masks and simplified PSFs. Final orbit and visual gates were not applied to injections. [Trials](results/injectedT+0.json)

## Failure of the November holdout

[CALC] The first October fit, without P5, predicts (8.03127893°, +3.56465009°) on MJD 58788.37 at T09. After the 0.25″ floor, the 3.44σ ellipse has semiaxes 62.79″ and 0.90″. The long axis is why a fixed central test can miss a real linkage. [Frozen prediction](results/prediction.json)

[OBS] PDR3 returned eight g products. Six have usable portions, but only four contribute at the nominal track. The fixed score is 0.63 with halves 1.58 and −1.36. The P5-conditioned point gives −0.58. Only 477 of the first 1,200 translated centers had the stricter five-frame coverage. Extending the stream and requiring four frames gives 1,398 usable fixed controls and an exceedance fraction of 0.256. The signal itself fails by a wide margin.

[STAT] The pre-registered whole-window test had five-frame coverage at 619/6,373 positions. No point met the temporal and split criteria. The best coverage-qualified joint score was 2.46. Of 620 control windows with any eligible position, 605 had no gated peak. The post-hoc four-frame maximum was 4.66 with blocks 1.88 and 4.85. The unrestricted maximum was at least this high in 508 of 1,800 translated ellipses. These windows overlap. The coverage-conditioned tail is not a standalone false-association probability. [Original](results/windowNOV.json) · [Relaxation](results/relaxedNOV.json)

[STAT] Injecting R + 0.5, +1 and +1.5 at 30 nearby coordinates per color gives 30/30 fixed photometric recoveries per level. Only 4/30 per level pass the five-frame window score conditions at the input position. At the exact center even the +1.5 case gives 8.66 versus 0.63 observed. These are ideal sources, repeated positions and known-input scores. They measure local sensitivity, without testing a full unknown-position search. The non-detection is real tension at covered positions. Coverage, color, rotational variability and a mistaken association remain live possibilities. [Nearby injections](results/injectNOV.json) · [Line injections](results/lineNOV.json) · [Images](results/november.png)

## Older HSC and DECam

[OBS] Additional header probes yielded three matching pre-October dates. In 2017 the R2 image had usable samples at 1,441/1,721 profile positions, with no other R2 epoch in the warp. In 2018 the g location had six comparison warps. The z exposure had no usable science on the predicted line. There is no three-date statistic or meaningful three-date tail. The bright R2 profile reaches 84 at unrelated positions. [Plans](results/earlyplan.json) · [Search](results/earlytest.json)

[STAT] The older 2013–2018 DECam search used 45 exposures with some profile coverage. Its maximum was 4.32 at s = −0.872, where s measures displacement in formal October-fit range errors. Only 9 and 13 frames contributed by epoch group, below the first coverage threshold. Twenty-nine of 500 displaced scans reached that joint score or higher. The large i signal on 2017 August 22 is stationary. The August 28 r and g frames gave values 3.28 and 2.60. Neither supports adopting individual astrometry. [Old profile](results/extension_old.json)

[OBS, post hoc] At that parameter the August 27 HSC point has filtered score 5.14. One adjacent profile sample, s = −0.868, gives 7.18. The point at (6.45822830°, +2.96132091°), MJD 57992.39999642 UTC, is 0.017″ from the selected sample and has estimated R2 ≈24.93. The position was selected using these pixels. The 2018 g score there is −0.28. A g comparison at the fixed 2017 position shows no obvious source. No usable z comparison is available. A red stationary object or an unrelated mover cannot be excluded. At the selected and refitted orbits the November g scores are −1.31 and −1.70. [2017 photometry](results/coincidence.json) · [November check](results/fixedNOV.json)

![2017 lead and DES checks, each compared with later images at fixed sky](results/coincidence.png)

[OBS] Other 2020 HSCLA probes illustrate the limits of footprint predictions. October 17 returned seven 150 s visits at each of the two diagnostic positions, all empty there. Three June dates returned other epochs. These tests give no flux constraint. October 14 was never used for a target test. The original bore table, subsequent small requests including 404/503 errors, and actual losses are retained. [Footprints](results/hsc.json) · [Extra headers](results/extra/) · [Mask test](results/coverage20.json)

## Conditional dynamics and identity

[CALC] The propagation uses topocentric directions, iterated light time, the Sun and four giant planets and DE440s. It uses a local Taylor expansion for Euclid and P5, and short local steps after propagation to each historical group. An independent DOP853 propagation agrees within 0.0001″ on the retained HSC coordinates. HSC times are noise-weighted group averages. The block centers use the same sky templates, so their systematic errors need not be independent. The fits assume independent 0.08″ errors per HSC coordinate and use the visit covariance for Euclid. [Integrator comparison](results/integration.json)

| [CALC] Assumed data | χ² / dof | Euclid range (au) | a (au) | e | i (deg) |
|---|---:|---:|---:|---:|---:|
| Oct + ten DET | 8.88 / 18 | 41.476 ± 0.520 | 48.50 ± 2.18 | 0.149 ± 0.045 | 1.175 |
| Same, HSC floor 0.16″ | 8.81 / 18 | 41.575 ± 0.966 | 48.94 ± 4.38 | 0.158 ± 0.087 | 1.176 |
| Same nominal errors, add P5 at 0.2″ | 9.46 / 20 | 41.138 ± 0.143 | 47.23 ± 0.62 | 0.127 ± 0.009 | 1.173 |
| Provisional 2017 + Oct + DET | 9.50 / 20 | 41.114 ± 0.230 | 47.30 ± 1.14 | 0.129 ± 0.016 | 1.173 |

[CALC] Elements are heliocentric osculating values in the J2000 ecliptic at JD 2460309.4278697544 TDB. The state arrays in orbits.json are barycentric equatorial au and au/day. The fitted line-of-sight parameter is a component relative to the Sun along the initial sightline. P5 residuals east and north are (−0.361, −0.336)″ for October alone with VIS and (+0.035, −0.060)″ adding 2017. A small joint χ² cannot secure the linkage. For example, the two October centers supply only four historical coordinates and the selection already used the Euclid motion.

[CALC, internal] Keeping just one Euclid DET point plus the proposed HSC positions predicts the omitted 18 VIS coordinates with maximum absolute residual 0.038″ and predictive quadratic form 9.43 including shared errors. Omitting the early or late October measurement gives maximum residual 0.118″ or 0.116″. Omitting 2017 gives a miss of about 70″ in the east coordinate but a broad predictive covariance. These are consistency checks on selected data. The adverse November outcome carries independent information.

[OBS] The first MPC ITF pass read 8,941,777 rows, with 57,528 exclusions or parse failures. It tested 13,719 sets against 444 sampled paths and proposed 1,141 associations. Of 1,071 non-spacecraft trials and 570 retries, 734 final fits converged and 24 passed loose numerical gates. These are not 24 identifications. For instance, SDZV168 has R ≈22.1, an initially small P5 residual and a nonconvergent solution that moved several arcseconds away on retry. H301796 has an unbound first optimum. The separate 3,278-row space-observer screen found no close match. A second ground pass along the October family retained 212 records within 300″ and seven groups within 45″. All seven joint fits fail. [Initial sets](results/itf.json) · [Fits](results/link_itf.json) · [Retry](results/retry.json) · [Second pass](results/recheck.json)

[OBS] The 10,376-object MPC Distant screen identified 2015 RN280 for a precise check. At P5, Horizons puts it about 262″ away with 24″ major 3σ uncertainty and motion (+0.132, −0.091)″/h. It fails K-02. The closest SkyBoT P5 return, 2008 QU6, is about 45″ away and moving rapidly. JPL's two-pass search finds nothing within 47″ there or within 121″ of either October block. The SkyBoT 2017 query has no close identification. These are time-dependent catalogue checks. [Distant](results/distant.json) · [P5](results/identity.json) · [October](results/october_id.json) · [August](results/identify17.json)

## Seasonal DECam tests and the retrospective alignment

[OBS] The NOIRLab annual searches span 2012–2026 in the preselected field, with processing duplicates initially grouped by exact time string. W84 midtimes use DATE-OBS + EXPTIME/2. Only available CCDs were sampled. Gaussian filtering and local background removal leave real stellar residuals. A shift in parameter s can move a long-baseline prediction far enough to miss a source or place it in a gap. The following tests use different orbit families. Original counts here are products. See the correction below for physical exposures.

| [STAT] Original family, without 2017 | Images requested / some coverage | Result |
|---|---:|---|
| [2013–18](results/extension_old.json) | 49 / 45 | Maximum 4.32, below threshold |
| [2022 and 2023 training](results/extension_recent.json) | 101 / 86 | Maximum 4.24, split −0.08 and 5.91. Thirteen of 500 displaced maxima as high |
| [2024–25 reserved](results/extension_validation.json) | 35 / 35 | Frozen fallback s = 0 gives −2.79 on 30 usable frames. Retrospective maximum 3.24 |
| [2025 June](results/june.json) | 7 / 7 | Maximum 2.57. One night only |

[STAT] The supplemental fixed tests of the October-only prediction, the −0.868 track and the best HSC+VIS refit also failed. Their independently normalized 2022–23 scores are −0.30, 0.68 and −0.40. In the reserved later season they give −2.64, −0.09 and +0.34. These comparisons use local circular offsets. The profile statistic uses common perpendicular offsets along the family. Do not interchange their scales. [Recent fixed](results/fixed_recent.json) · [Validation fixed](results/fixed_validation.json) · [June](results/fixed_late.json)

### A distinct stronger branch after adding the tentative 2017 position

**[OBS] Exposure-count correction.** DECam EXPNUM 1107486 on 2022 June 18 occurred once. Its v1 and yse products have time strings one microsecond apart. They entered the original run twice. The original 101 recent requests correspond to 100 exposures and 86 covered products to 85 exposures. Both edge products are absent from the final display and offset fit. The next paragraphs preserve original numbers.

**[STAT] Use the [v1-only rerun](results/retaining_v1.json) for the main retrospective comparison.** The first family still fails (maximum 4.28). The 2017-constrained family gives **5.846 at index 939, with 77/97 positive**. Seasonal values are 3.39, 3.42 and 3.81 on 31, 34 and 32 frames. No displaced maximum exceeds 4.50. Removing September 27 gives 5.55. The [yse-only rerun](results/retaining_yse.json) gives 5.835 at the same index. Neither version passes the threshold. The plot uses v1. The numerical findings below describe the original run unless specified.

**[STAT, post hoc] The position of the maximum repeats across subsets of the archive.** Adding the August 2017 position changes the family itself. At s = +0.316 on the new profile, index 939, 78 of 98 valid frames are positive in 2022–25. The three groups give 3.41, 3.42 and 3.81. The joint score 5.854 exceeds all 500 displaced scan maxima (largest 4.47), but **fails the predeclared ≥7 criterion**. The add-one fraction 1/501 describes the local experiment. The scans share real sky, and the 2017 lead and this family were chosen using earlier work. No global probability follows. [Profile](results/region17.json) · [Scan](results/post.json)

![Profile agreement and sensitivity tests](results/profiles.png)

[STAT, post hoc] At the locked index, removing September 27 2023 including both scores above 30 leaves 5.56. Capping at 2 gives 6.38, the median statistic 6.17 and a sign statistic 5.47. Removing individual UTC dates gives 5.26–6.44. After removing all three |score| >4 frames, 76 of 95 are positive, including 26/32, 23/31 and 27/32 by season. The r and i comparisons are stronger than g and z. There is a competing maximum. Leaving 2022 out selects index 973 and predicts only 0.47 there for 2022. Omitting 2023 selects 939 and gives 3.42 for that season. Omitting the last season selects 972 and gives 2.95. This weakens a unique-solution interpretation. [Sensitivity](results/robust.json) · [Control and bright frames](results/rejected.png)

[STAT, post hoc] Testing the locked track on previously searched older images gives 24/26 positive and 6.94 using local translations. Scanning the same family with the perpendicular controls gives 6.65 at 939 and its maximum one sample away. After removing all |score| >4 inputs and excluding the entire 2017 season, **13/13 are positive, the maximum is at 939, and the score is 5.04**. All 500 displaced maxima are lower. The older data, including the choice of the 2017 association and the reuse of survey pointings, are not independent. The June 2025 score on this branch is −1.21. [Older trials](results/oldscan.json) · [Fixed comparison](results/other939.json)

[CALC, post hoc] This same track predicts the weak November 2019 four-frame peak to about 0.04″. The fixed score there is 4.60 with blocks 1.87 and 4.78. The 2018 g exposure gives 3.37, and z lacks coverage. These are interesting alignments that still fail the original requirements. The November image had already been searched. Neither g measurement was used as an astrometric constraint.

[OBS] One additional set was reserved after locking the track. Of 18 unused exposure times, 10 yielded retrieved CCDs and only eight gave valid samples, all in the Y filter. Their fixed score is −1.30, halves −1.77 and −0.18, with 3/8 positive. One response before clipping is −24.61. This is another failed test, in a different band with no demonstrated sensitivity at the target brightness. [List](results/spare_plan.json) · [Result](results/sparetest.json)

### What an orbit near the repeated maximum would mean

![Fixed-track season stacks after excluding large individual responses](results/seasons.png)

[CALC] The displayed 115 images span 2013 September 11 to 2025 January 14. They pass |score| ≤4 and the 18-pixel cutout margin. Both products of the duplicate 2022 exposure have a margin of 17.58 pixels and are lost under this stricter edge condition. All panels use the same index 939. North is up, east is left. The combined filtered centroid is 0.07″ from prediction. The 2024–25 centroid is offset by 0.62″. Comparing this image to the real 2013 SE106 control checks the direction and centering convention. Pixel clipping and local dispersion in these images differ from the profile scan statistic. [Image centers and contributing IDs](results/season_centers.json)

[HYP] A **working ephemeris**, conditional on the full association, has a ≈47.67 au, e ≈0.1343 and i ≈1.173°. For this sensitivity fit the four non-overlapping groups constrain changes in weighted mean sky position. Errors are at least 0.20″ per coordinate, larger for noisy groups. A weighted mean over multiple years is an approximation to a position offset. It is not a measured astrometric position at an arbitrary average date. P5, November g, 2018 g and the spare Y data are excluded.

| [CALC, post hoc] At JD 2460309.4278697544 TDB | Value |
|---|---:|
| Euclid range | 41.1883 au |
| Semimajor axis, eccentricity, inclination | 47.6725 au, 0.134287, 1.17313° |
| Ascending node, argument of perihelion, mean anomaly | 193.760°, 187.007°, 355.986° |
| Perihelion and aphelion | 41.271 and 54.074 au |
| Conditional χ² / dof | 19.54 / 28 |
| Local linearized σ(a) at 0.20″ and 0.40″ floors | 0.0055 and 0.0078 au |

[STAT] Omitting individual DECam groups gives a range of 47.6666–47.6825 au in a. Removing the 2017 HSC row leaves 47.6723 au, but those stack centers already depend on it. Removing all DECam constraints returns 47.30 ± 1.14 au. The small covariance of the offset fit describes only a local mode after selection. It omits the cost of selecting this family and stacking motion, foreground correlations, uncertainty in the simplified PSF model and rival modes. **Do not quote a centiau precision or a securely established 2013–25 arc.** The fit is useful for predicting a future independent epoch. [States, full element sets and dropping tests](results/offsetfit.json)

## Assessment

[STAT] The strongest evidence beyond the single October mover is the alignment of the older and later DECam maxima and the weak HSC g hints on a common, retrospectively selected branch. Repeated astrometric agreement makes this a high-priority linkage candidate. The independent tests and pre-registered score thresholds remain decisive limitations. The original grade, catalogue status and formal survey counts are unchanged. A new opposition in a deep red band with sky subtraction, an unoptimized prediction and an independent multi-hour rate would most directly test this identification.

[OBS] Data sources include ESA Euclid data processed by the Euclid Consortium and served by IRSA, NOIRLab's Astro Data Archive including DES and other Blanco DECam programs, Subaru HSC via [HSCLA](https://hscla.mtk.nao.ac.jp/) and [HSC-SSP PDR3](https://hsc-release.mtk.nao.ac.jp/), the MPC ITF and Distant files, JPL Horizons, DE440s and SB Identification, and IMCCE SkyBoT. Data and processing credits are retained in the linked project sources. Large science products stay outside git.
