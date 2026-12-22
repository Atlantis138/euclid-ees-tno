# P1-589 | Can the two arcs belong to different objects?

22 December 2026 · [Protocol](PROTOCOL.md) · [Reproduction](REPRODUCE.md) · [Manifest](results/MANIFEST.json) · [Previous search](../2026-12-22-p1589/REPORT.md)

**[STAT] The motion measured in 2020 is unusually close to the prediction from the 2023 arc and the 2020 mean position. A common orbit remains credible. The identification is conditional, and no additional season qualifies for astrometry.** P1-589 remains an unconfirmed grade B candidate.

[OBS] A new reduction of previously searched DECam images gives a three-season peak of 7.16 at a single frozen targeting state. The season scores are 3.54, 4.23 and 4.72. [STAT] The signal merits a future independent test. It is sensitive to a bright background source and its location does not extrapolate consistently from two seasons to the third. The original six-parameter fit stays unchanged.

![Orbit profile, interloper sensitivity and retrospective photometry](results/audit.png)

[CALC] A shows the low-χ² portion of the original radial profile. B uses a population model in a 0.08 deg² footprint for a single VIS arc. C zooms into the central part of the full search over ±2 in both coordinates. D compares scores after selection with withheld-season predictions using fixed central weights. This last comparison reuses the same images.

## 1. What the original holdout tested

[OBS] The [astrometry](../2026-12-22-p1589/results/astrometry.csv) comprises ten Euclid VIS DET measurements over 8.38 hours on 31 December 2023 and four nightly positions from 61 different HSC-r2 exposures of 150 s on 14–17 October 2020. The previous report reconciles VIS 24.79 in the Phase 2 input with the survey website median of 24.77. The [earlier link fit](../2026-12-22-p1589/results/fit_link.json) excludes the P5 candidate peak and every other DECam measurement. Its prediction of the withheld HSC night missed by 0.0573″ and none of 500 evaluable displaced tracks reached its score. That test addressed sky noise and background objects near the HSC prediction.

[CALC, retrospective] I removed all VIS data and used only the positions on 15–17 October to predict the 14th. Straight-line extrapolation misses by 0.396″, with 0.149″ combined error per axis. A quadratic misses by 0.206″ with 0.368″ error. A more informative short-baseline model fits linear transverse barycentric motion after adding back the projected displacement of Subaru, including the Earth and the observatory. It treats depth along a fixed line of sight as constant and corrects differential light time. It needs no measurement from the 14th to set its slope.

[CALC] At 50 au this last miss is 0.033″. Over a 20–100 au grid spaced by 0.25 au, the heliocentric transverse speed alone remains below local escape speed from 44.25 through 65.50 au. Across those trials the misses are **0.021–0.083″**. The kinematic cut is a necessary approximate condition with unknown radial speed. The interval has no statistical confidence level. For the known object 308933, with only two nights available to predict the third, the same test gives 0.067–0.246″ over the corresponding feasible grid. [Local trials](results/local.json)

[STAT] A genuine unrelated HSC moving object could also predict its own fourth night well. The close prediction establishes continuity of the four HSC nights, with little discriminating power over the distance range. The question of identity across years requires a separate test.

## 2. How much independent motion information remains?

[CALC, retrospective] Use the earlier observer states, light-time model, DE440s and gravitational perturbations, with 0.08″ per nightly HSC coordinate and a 0.01″ VIS visit floor added as a shared covariance term. For each arc, whiten the positions and the constant, linear and quadratic time columns. Orthogonalize in that order. Fit six parameters to every mode of one arc and only the constant mode of the other. Predict all nonconstant modes that were withheld. Their predictive covariance in whitened coordinates is I + J C Jᵀ, where C comes from the restricted fit and J differentiates the hidden observables. Using the mean **position** of the other arc is essential. This is a test of the remaining motion constraints at an already selected location.

[CALC] The checks on 308933 give a rate residual of (−0.00004, −0.00078)″/h against Horizons. Simulated Gaussian errors verify the mode transformation. For the target, the joint χ² is again 5.942 for 22 degrees of freedom. The following rates are generalized least-squares slopes in east and north, in arcsec per hour. They are averages over the actual topocentric sampling and need not equal the instantaneous rates.

| [CALC] Motion withheld | Predicted | Measured | Predictive σ per axis | Two-axis χ² | Upper tail |
|---|---|---|---|---|---|
| HSC | −2.349665, −1.110724 | −2.348689, −1.111488 | 0.04653, 0.01937 | 0.298 | 0.862 |
| VIS | +0.151567, −0.077922 | +0.153440, −0.078721 | 0.00362, 0.00271 | 0.290 | 0.865 |

[CALC] The HSC predictive ellipse is very narrow across its long direction. Its principal standard deviations are 0.05037 and 0.00198″/h. The HSC slope measurement alone contributes 0.00151″/h per coordinate. Retaining the off-diagonal covariance matters. The full HSC prediction statistic is 0.426 for six coordinates, compared with 0.425 from the nonlinear fit cost change. For VIS it is 5.808 for eighteen, compared with 5.806. The observed VIS acceleration projected on the antisolar direction is 0.00256″/h² against a prediction of 0.00215 with combined σ 0.00211. The small residuals are consistent with conservative errors or correlations. See [contrasts, Jacobians summarized as covariances, and free image rates](results/cross.json).

[STAT] Neither direction triggers the predeclared 0.01 tension check. Both tests measure much of the same information, so their probabilities cannot be multiplied. The HSC search already used a VIS-compatible motion bank. Retrospectively removing the measured rate cannot undo that selection. The free image-rate check is much weaker on the two short nights. On 16 October the north component differs by 0.34″/h, about 2.4 formal errors, and on 17 October there is a nearby background source. The first two long nights provide better estimates.

[CALC] Both restricted optima remain bound. With HSC motion hidden the semimajor axis is 51.85 au. With VIS motion hidden it is 65.60 au. The original conditional solution has a line-of-sight range of 50.56 au, radial component +1.81 km/s, a = 56.30 au, e = 0.439 and i = 12.21°. The Δχ² ≤ 1 radial profile allows a = 48.5–74.3 au. The transverse velocities and projected positions constrain the linkage much more tightly than they determine orbital energy. A change in the weakly measured radial component changes the energy and therefore a.

### Absolute reference check

[OBS] Gaia DR3 sources with measured proper motions, RUWE below 1.4 and G from 14 to 21 were propagated for proper motion and parallax to the HSC epoch. Each of 37 control images and 61 target images had at least five usable matches within 0.35″. [CALC] The nightly Gaia-minus-HSC shifts in east and north are (+16.7,+4.1), (+12.0,−5.8), (+12.5,−4.6) and (−7.2,−3.6) mas. Medians within 180″ have magnitudes below 16 mas. Applying the nightly translations gives a = 56.09 au and e = 0.437, χ² = 5.946. Varying the HSC floor from 0.04 to 0.16″ gives 60.51 to 53.26 au after the translations. The two-axis HSC discrepancy is 0.284 with translations at the reference floor. [Gaia results](results/gaia.json)

[STAT] Broad HSC WCS shifts do not drive the match. Translation alone does not correct blending, local distortion, the reference frame of VIS or time-dependent photocentre errors.

## 3. Could a different real TNO fit?

[CALC, retrospective] The null conditions on this one Euclid arc. The four first-search tiles each span 0.20° × 0.10°. Use their summed area, ignore gaps and overlaps, and assume perfect detection of unrelated movers. Divide each into 12 × 6 cells and translate from the 15th to the four-night mean. Fit the predicted HSC rate ellipse separately for every cell. All 288 optimizations converge and 207 central fits are bound. The principal estimate applies no bound requirement. The [field solutions](results/field.json) and [null calculation](results/null.json) also include the contribution from cells with bound centers.

[CALC] From the earlier MPC Distant snapshot, retain bound states at heliocentric distances 20–100 au. Transport their radial, longitudinal and latitudinal velocity components to the sightline while retaining their radii and paired rates. Compute motion at the actual HSC times with topocentric reflex, solar acceleration and differential light time. The baseline latitude cut of 2° gives 2,394 objects. The 1° and 4° checks give 1,339 and 4,196. Smooth the paired rates with Gaussian widths of 0.05, 0.15 and 0.30″/h, including the HSC rate error in the baseline replication. Integrate over each predicted ellipse and average over the tiles. For surface density ρ and match fraction f, the conditional Poisson probability of one or more coincidences is 1 − exp(−0.08 ρ f).

| [CALC] Rate χ² at most | Fraction per field mover | 7 deg⁻² | 20 deg⁻² | 60 deg⁻² | 150 deg⁻² |
|---|---:|---:|---:|---:|---:|
| 0.298, measured | 0.000130 | 0.0073% | 0.0208% | 0.0623% | 0.156% |
| 1 | 0.000437 | 0.0245% | 0.0700% | 0.210% | 0.523% |
| 6 | 0.002678 | 0.150% | 0.428% | 1.28% | 3.16% |
| 25 | 0.011669 | 0.651% | 1.85% | 5.45% | 13.07% |
| 60 | 0.028609 | 1.59% | 4.47% | 12.83% | 29.06% |

[CALC] Across nine population choices the measured-threshold fraction ranges from 0.000062 to 0.000137. Artificially concentrating all density at the highest possible kernel density with the same 0.05″/h smoothing gives a much looser area-times-density ceiling of 0.00556 per mover. Narrower unmodelled structure could violate that assumed ceiling. The original simulation gave 221/2,000,000. Ten further independent batches gave 2,564/20,000,000, with a 95% binomial interval of 0.0001233–0.0001333. This interval measures Monte Carlo error only. In the last two million draws, 177,673 lay within 0.6″ in four-dimensional two-night displacement of a search-bank trajectory, including 263 of the 264 draws matching as well as observed. This is approximate geometric reach. It omits pixel response, the first-night peak selection and human inspection. [Replications and geometry](results/risk.json)

[CALC] Full nonlinear checks on 216 draws stratified by discrepancy all converged. Among 36 draws with rate χ² below 1, median predicted and refitted rate penalties were both 0.505, 30 final orbits were bound and the median cost including four additional noisy HSC contrasts was 3.62. The median rate penalty at 25–60 was 44.52 in the approximation and 45.28 on refitting. The far tail is nonlinear. These are checks of the rate approximation, with no reweighting of stratified draws into a survey estimate. [Refits](results/null_refit.json)

[STAT] **The table cannot be read as the probability that P1-589 is misidentified.** The first row uses the observed match chosen after the search. The other rows show the effect of looser criteria, not the implementation of the original selection algorithm. The original survey estimates about 7 deg⁻² to VIS 25 and 27.5 deg⁻² to VIS 26. HSC has a different band and depth. The other densities are sensitivity scenarios. Catalogued orbits have discovery biases, the population is approximated at one field center, and this model does not include all candidate searches, spurious image features or priors on successful recovery. The chance for a real unrelated mover and the false peaks in blank sky are different problems.

## 4. A three-season DECam lead

### Why repeat an unsuccessful search?

[OBS] Under the [original rules](../2026-12-22-p1589/PROTOCOL.md), the 2014–18 and 2022–January 2024 maxima were 3.66 and 1.87, with no selected track. The reserved October 2024–January 2025 data scored 0.20 at the nominal orbit. Their later maximum, 4.23 at s = +0.168, had halves of 4.28 and 1.90 and six higher translated scans. Neither of the two June 2025 peaks followed the motion. Those outcomes stand.

[CALC] The radial profile optimizes the other five parameters at each fixed line-of-sight velocity. Perturbing those parameters within their conditional covariance adds a transverse mode with 1.139″ RMS across the new exposures. The next mode has 0.009″ RMS. A narrow scan down the center can miss meaningful signal. I projected the position Jacobians across the profile, used a singular value decomposition and transported the first conditional mode in whitened observation space to the other radial coordinates. The costs of unit steps remain 0.999–1.002 in χ². [Mode calculation](results/width.json) · [Transport](results/transport.json)

[OBS] There were science HDUs for 126 visits. I obtained Legacy Surveys DR10 reference cutouts for all 126 after backoff and serial retries. Ten used r in place of the requested band. Of 188 science HDUs, two had too few calibration stars, leaving 124 visits usable somewhere. The reference was registered on a common tangent grid, convolved to several widths and fitted together with spatial derivative terms using robust regression. The science PSF filter subtracts a broader Gaussian. Per-CCD weights use the median filtered amplitude of Gaia G 16–20 stars propagated to the observation date, scaled to 24.6 mag and multiplied by relative factors 0.45, 1, 1 and 0.55 in griz. Weights are capped at three times the median. These are depth proxies with color assumptions. The magnitudes below are approximate. [Templates](results/templates_target.json) · [Responses and losses](results/maps_target.json)

[CALC] At the known position of 2013 SE106, 22 exposures give 6.79 in the scan pipeline, with both control splits positive. The grid maximum is 0.28″ from Horizons and the fitted central offset is 0.17″. This passes the control required for processing. The two dates do not demonstrate efficiency for faint three-season recoveries. [Control](results/recover_control.json) · [Image](results/stamps_control.png)

[CALC, post hoc] Propagate 1,001 radial points (s from −2 to 2) × 21 transverse values (t from −2 to 2) through the actual observation times. Check interpolation and local WCS linearization within 0.025″. Sum clipped, weighted PSF residuals and standardize with the translated samples. Require five frames per season and at least half the local median count. Each of 500 translated scans applies the same 21,021-point search, displaced 12–55″ normal to the nominal curve. Compare each control's largest valid joint score to the target maximum. The samples within and between translates are correlated.

| [CALC] Location | 2022 | 2023–Jan 2024 | Oct 2024–Jan 2025 | Joint |
|---|---:|---:|---:|---:|
| Original nominal orbit | −0.99 | 4.07 | 0.70 | 2.19 |
| Earlier s = +0.168, t = 0 | −1.33 | 2.31 | 2.68 | 2.42 |
| Frozen s = −0.056, t = +0.8 | 3.54 | 4.23 | 4.72 | **7.16** |
| Same point without MJD 59827 | 2.09 | 4.23 | 4.72 | 6.51 |

[OBS] The three grid points clearing the joint and split cuts are immediate neighbors in a single peak. The best uses 38, 23 and 40 visits over 55 UTC dates. None of 500 displaced maxima exceeds it, giving a finite-sample rank 1/501. Their highest value is 5.14. The selection at 29854cb predates the new stamp inspection. The [state](results/peak.json) has Δχ² = 0.643 on VIS and HSC, range 50.551 au, radial component +1.768 km/s, a = 55.77 au, e = 0.430 and i = 12.21°. This is one orbit in the existing family, with no new fitted astrometry. [Frozen grid points](results/frozen.json) · [All scores and controls](results/recover_target.json) · [Surface](results/surface.npz)

### Does the peak behave like a source?

![Registered science, static component and residuals at the single frozen state](results/stamps_target.png)

[OBS] North is up, east left. Each bar is 2″. The ring radius is 1.05″. The top row reconstructs the filtered science signal from the residual and local fitted model, with approximate edge treatment. The middle row shows the fitted component. The bottom row shows the actual shifted residuals. Displayed stacks use clipped values and local weights before the robust final score normalization. Each panel is a stack along the moving trajectory. [Stamps and visit contributions](results/stamps_target.json)

- **[OBS] Date leverage.** Both alternate-date groups have positive unstandardized scores, 5.35 and 5.22. The largest single-date drop is 0.65. In the 2022 image a strong stellar feature overlaps the predicted path. On MJD 59827 the i exposure has a fitted static amplitude of 37.36 in filter-noise units and a residual of 11.71 before clipping. Removing both visits on that date takes the joint score below 7 and the 2022 score below 3. The other two seasons remain positive.
- **[CALC] Shape and position.** The joint core fit gives offset 0.417″ and FWHM 3.28″ compared to an approximate filtered expectation of 1.71″. The fitted background hits its lower bound. The 2022 and final-season offsets of 0.596″ and 0.502″ trigger the 0.5″ warning. Expanding the fit radius to 3″ gives offset 0.443″ and width 2.16″. On 100 subpixel injections at equivalent 24.6 mag the wider-fit median width is 1.78″, three are as broad and none is as displaced. These simulations assume an accurate trajectory and an ideal Gaussian PSF. They omit ephemeris mismatch and registration errors.
- **[OBS] Registration.** One hundred of the 101 contributing frames have at least four usable Gaia centroids. Their weighted science-minus-Gaia mean in east and north is (−0.089,+0.097)″. It varies across seasons and is (−0.142,+0.162)″ in the middle season. The known control gives (−0.088,+0.095)″. [CALC] This displacement is in the direction of the wider-fit peak (−0.310,+0.316)″ but explains only part of it. No shifts were applied. [Target](results/registration_target.json) · [Control](results/registration_control.json)
- **[CALC] Cross-season prediction.** Combining the two remaining normalized surfaces with central effective weights and testing their optimum on the omitted season gives 2.52, 3.27 and 1.01 respectively. The last omission predicts (−0.080,+1.0), visibly different in the best-constrained late-season direction. These are retrospective diagnostic predictions. Earlier inspection prevents a blind claim.
- **[CALC] Randomization.** Assign a common random sign to the weighted residual contributions of each UTC date, preserving same-day correlations and taking the maximum over the full valid surface. Zero of 2,000 exceed 7.16. The largest signed value is 5.27. The two-date control has only four possible sign patterns and 510/2,000 are tied or higher to numerical tolerance. This check relies on sign symmetry and independence across dates. Shared background residuals and selection of the reprocessing method limit its interpretation. [Target](results/conditional_target.json) · [Control](results/conditional_control.json)

[CALC] The scalar 500-offset transfer approximation predicts a median score 7.76 and 374 passing at equivalent 24.6 mag. The separate subpixel experiment renders Gaussian stars, applies both Gaussian kernels to the raster and superposes the resulting image on real displaced filtered samples using linearity. It holds the fitted reference coefficients, sky noise and masks fixed. All 100 pass the score and split cuts at each of 23 and 24 mag. At 24.6 the median is 7.69 and 79 pass, with 21 below the joint cut. The earlier scalar check at 25 mag yields 24/500. These are fixed-path throughput tests. They do not repeat peak discovery, PSF cuts or sky selection, and omit source shot noise and changes in template fitting. Exact-path recoverability does not guarantee usable ephemerides or unbiased centroids.

[STAT] The numerical threshold was met in a retrospective search. The later shape and date checks point to contamination or imperfect registration, and the predictive support is uneven. The signal may contain a moving source, a mixture with structured residuals or a chance alignment. **Keep it for targeting only.** Its rank under either null cannot be converted to a global significance or used to claim a narrow semimajor-axis uncertainty.

### The original parallax clue

[OBS] The 3.92 candidate at about 50.65 au was not used to define the state or pick a peak. At the original no-P5 predicted place, the auxiliary 22 difference-filtered images score 4.20, with one of 500 displaced tracks higher. The 30 December r score is 0.28. On 31 December the four g and fifteen z exposures score 1.65 and 4.32, jointly 4.44. The known SE106 stack scores 7.16 with this different displacement and normalization scheme. [Target](results/stripe_target.json) · [Image](results/stripe_target.png) · [Control](results/stripe_control.json)

[STAT] The score and date-split conditions fail. These images overlap the original observing period. The earlier raw results, 0.37 in r, 1.90 in g and 4.00 in z, remain on record. P5 supplies no adopted measurement or independent opposition.

## 5. Other epochs and identification

### DECam outside the original detectors

[OBS] I compared the earlier calibrated index with 2019–26 raw metadata and searched Mosaic3 in 2015–19. Within the queried sky box and time-dependent prefilters, 181 raw visits had calibrated time matches, with no additional Mosaic3 opportunity. This is limited to the sampled region and exposure selection. I checked 209 DECam header sets, including 54 additional pointings and the 155 earlier jobs. Retrieval produced 25 previously unused griz science HDUs in 17 visits on nine dates. Seven HDUs belong to already examined visits. Distinct visits are counted only once on any track. [Metadata](results/other.json) · [Chips](results/chips.json) · [Jobs](results/outer_jobs.json)

[CALC] For the outer CCD test the SE106 check is 8.96 at its known position. The science search used 10,001 values of s and 500 matched translated scans. Only 2,165 target values met both coverage cuts. The nominal state lacks coverage here. The largest qualifying score is 3.48 with halves 4.42 and 1.07. Of 500 evaluable translated maxima, 468 reach it. The unrestricted maximum of 4.42 cannot pass even before the split tests. [Outer scan](results/outer_scan.json) · [Control](results/outer_control.json)

[OBS] After freezing the new three-season peak I re-evaluated all other indexed grizY exposures of at least 10 s at its fixed coordinates, excluding the original two seasonal job lists and the parallax programme. Of 63 prefiltered jobs, 14 cover the location. A 2015 z image lacks sufficient calibration stars. The 13 usable visits in 2014–18 cover nine UTC dates, including two newly used Y exposures. The four June 2025 visits remain off chip. [Footprints](results/opportunities.json) · [Calibration](results/old_maps.json)

[CALC] The old stack scores 0.72 with alternate dates 0.73 and 0.44. There are 110/500 equal or higher offsets. The two Y images alone score 0.39 and have insufficient coverage for the split test. A fixed 24.6 mag response model gives a median 3.79 in the full old set. DR10 can include old DECam exposures, potentially subtracting part of their signal. The Y reference is r and may leave color residuals. [Old result](results/old_test.json) · [Image](results/old_test.png)

### Pan-STARRS 1

[OBS] I used single-epoch PS1 skycell warps and F51 positions. The metadata search sampled June–December along the 2009–15 track, with 90 initial pointings and 58 near-exact probes for the nominal orbit. The actual matched epochs are in 2009–14. The initial [index](results/panstarrs.json) has 106 warps, 88 in griz. The [repeat](results/panstarrs_peak.json) gives 108, with 90 in griz. I downloaded 240 × 240 science cutouts and used FITS time scales, half-exposure timing and each warp's WCS. The Eris control scores 9.03 in eight images and 7.58 and 6.68 on two dates. It verifies placement and gross response. It is brighter than the target and has fewer than six exposures per split. [Eris](results/ps1_control.png)

| [OBS, CALC] Fixed trajectory | Usable / griz | Dates | Before 2012 | Later | Joint | Blank exceedances |
|---|---:|---:|---:|---:|---:|---:|
| [Original no-P5](results/ps1_target_test.json) | 61 / 88 | 22 | −0.24 | −0.89 | −0.79 | 388 / 500 |
| [Frozen DECam peak](results/ps1_peak_test.json) | 50 / 90 | 22 | −1.11 | −0.08 | −0.80 | 391 / 500 |

[OBS] All 178 requested target stamps returned. Masks or insufficient sky account for the [27 original](results/ps1_target_loss.json) and [40 repeat](results/ps1_peak_loss.json) exclusions. There are 42 common usable midpoints. The repeat's locations are 35–128″ from the original trajectory, with median separation 82″. Cutout footprints may overlap. [Original image](results/ps1_target.png) · [Repeat image](results/ps1_peak.png)

[CALC] Both subpixel injection sets give 0/100 passing the joint and split score gates at 24 and 24.6 mag. At 24.6 their medians are 2.10 and 1.78. At 23 mag the counts are 98 and 58. The original scalar-response test gave 0/500 at joint score ≥7 for 24.6 mag on the nominal path. PS1 header zero points, Gaussian seeing and fixed relative colors define these approximate tests. A positive-night count uses nights having any positive exposure and is only descriptive. Both stacks fail even the first score gate. [Nominal transfer](results/transfer_target.json) · [Repeat transfer](results/transfer_peak.json)

[CALC] On 16 October at 11 UTC the three adjacent selected DECam trajectories differ from the best by up to about 9.1″ in 2010, 3.7″ in 2014 and 0.71″ in 2018. This is a comparison of neighboring samples, with no assigned probability. Use [their positions](results/spread.json) together with the [much broader astrometry-only family](../2026-12-22-p1589/results/epochs.csv). Neither fixed old-epoch search excludes the candidate.

### Rubin, Subaru, CFHT and other archives

[OBS] Two public Rubin visit databases match the hashes in the P1-574 study. The polygon procedure recovers its seven prior visits in each. The same eight unique LSSTCam visits in July 2025 contain the P1-589 nominal position in both databases. Three are r and five z. Their best quoted single-visit depths are 23.82 r and 22.89 z. These are metadata checks. No Rubin image or alert detection is inferred. Chip gaps and camera masks are unresolved. [Visit list](results/rubin.json)

[OBS] The repository's [archive coverage note](../../brief/supplement/MISSING.md#L36) says that SMOKA had announced suspension from December 2026. Requests for the service and a known 2020 HSC log again returned HTTP 503. The homepage error describes a remote connection failure. The separate ADC probe returned 403 and the Subaru information page did not establish a current timetable. HSCLA's own page states that its April 2026 release extends through 2020. It does not resolve 2021–22 coverage. The [previous HSC search](../2026-12-22-p1589/REPORT.md) separately tested the 2019 pointing lead. No independent notice verifying the maintenance mechanism or a reopening date was obtained.

[OBS] CADC services including the CFHT pages, TAP and SSOIS returned 503. The ESO TAP control timed out. The first three completed annual attempts in the ordered output also failed, triggering the stop. The request log includes three additional failed jobs already started. The Japanese Virtual Observatory and Gemini probes were connectivity tests only. A failed service says nothing about whether it holds useful images. [Service probes](results/services.json) · [Notice log](results/notice.json) · [ESO](results/eso.json)

### MPC unlinked observations and known objects

[OBS] The earlier study examined 8,941,777 ITF lines and used a second interpolated ground-based search within 300″ of the profile. I used all 252 retained observations, without the additional 45″ or eight-minute cuts. The H200024 parser control and the earlier 0.0573″ withheld-night prediction both reproduce. There are 88 sets by UTC day, site and tracklet, comprising 36 pairs, 28 triples and 24 four-point sets. [Fit records](results/itf_full.json) · [Original lines](../2026-12-22-p1589/results/recheck.json)

[CALC] All 88 fits converge at 0.30″ per ITF coordinate. None passes. The lowest added χ² is 42.86 for s37d9b from site 645 on 16 October 1999, two observations only five minutes apart. Its maximum ITF residual of 0.465″ alone could be misleading. The combined penalty exceeds the threshold of 25. These older trials inherit the previous time window, tube boundary, parsing and satellite exclusions.

[STAT] The previous Distant, SkyBoT, JPL and motion checks found no reliable K-02 counterpart. This audit adds no accepted astrometry that would resolve the ambiguity. The negative screens do not establish novelty or priority.

## 6. Decision record and limits

[OBS] The base is a54b217. The follow-up protocol was committed at eab06ae at 14:25:14 UTC, before the earliest logged request at 14:25:39. f646884 specifies Gaia comparisons. d3febb8 retains earlier diagnostics and freezes the new PS1 and outer-HDU search before pixel requests. a765c1b fixes difference photometry before the templates. eacd345 specifies ITF and Rubin tests. 99a31ea freezes the stripe and subpixel experiments. 29854cb preserves the numerical hits before stamps. e36fe2b, 25b1e3b and 55f9e11 set the follow-ups after disclosing the preceding results. Timestamps in the protocol are approximate to a minute. Git records exact freeze times.

[OBS] Technical repairs included shortening a failed Horizons time-list request, a serial backoff after template rate limits, recognizing mixed-case Rubin Polygon strings, disambiguating imported study modules and correcting array names and a job identifier. The original PS1 transfer approximation was supplemented by the registered subpixel test. For small offsets the displacement controls share pixels, and daily sign reversals preserve only part of the real dependence. Nominal scores, failed tests and the later diagnostics are all retained. The [manifest](results/MANIFEST.json) contains 742 successful products and 32 unsuccessful product keys, including failed first choices with working alternatives. The three direct service responses are logged separately.

[STAT] Under the original rules **no additional epoch passed**. Under the retrospective reprocessing rules the grid maximum passed numerical screening and remains at most weak support for additional seasons. The same pixels entered earlier decisions. No new astrometry, orbit update, grade change, identity claim or external submission follows. [Project status](../../docs/STATUS.md) and [R-15 / Q-13](../../docs/OPEN_ISSUES.md) describe the evidence and open question. The website retains its survey entry and median VIS value. No new durable rule was introduced.

[HYP] The highest-value independent test would use a deep sequence with repeated motion on a separate opposition. A 2021–22 HSC log or later deep imaging could provide this. The frozen DECam state can be tested alongside the original full uncertainty region, preserving pixels outside the preferred track and a genuinely untouched date.

## Data credits

This work uses ESA Euclid data from the Euclid Consortium via IRSA, and ESA Gaia data processed by DPAC. It uses the Hyper Suprime-Cam Legacy Archive at Subaru, the DECam instrument on the Víctor M. Blanco 4 m Telescope at CTIO via the Astro Data Archive at NSF NOIRLab, the DES Collaboration, the [DESI Legacy Imaging Surveys](https://www.legacysurvey.org/acknowledgment/), Pan-STARRS1 data via STScI, Rubin public visit metadata, the Minor Planet Center and NASA/JPL Horizons and DE440s. The [original study acknowledgements](../2026-12-22-p1589/REPORT.md#data-acknowledgements) also apply to its reused data, including the Subaru Telescope and Astronomy Data Center at NAOJ and the cultural significance of Maunakea.
