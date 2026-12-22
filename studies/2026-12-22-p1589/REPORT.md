# P1-589 | A four-night Subaru precovery candidate

22 December 2026 · Targeted archival study · [Protocol](PROTOCOL.md) · [Reproduction](REPRODUCE.md) · [Data manifest](results/MANIFEST.json)

**[STAT] The four-night HSC sequence passes the pre-registered linkage and withheld-night tests.** [OBS] A moving point source appears in the northern field on 14–17 October 2020. Its independently withheld position is 0.057″ from the prediction based on the other three nights and ten Euclid VIS measurements. [HYP] The observations strongly support a common object. P1-589 remains an **unconfirmed candidate**, survey grade B. No submission, contact, catalogue change or public release.

**[CALC] The conditional arc is 3.211 years.** The preferred fit excludes DECam. It tightly constrains the 2023 line-of-sight range near 50.56 au and inclination near 12.21°, while semimajor axis and eccentricity remain uncertain. Two observing seasons provide much less leverage on the radial velocity than an additional independent opposition would. No other historical epoch passed.

![Three selection nights, showing early and late fixed-sky stacks, motion stacks and split differences](results/training.png)
![Independently withheld night, processed after the prediction was committed](results/hold.png)

[OBS] Each stamp spans about 12″, north up and east right. The circles indicate the input path, including its mean displacement for each fixed-sky half. The images use separate display stretches. Photometry and validation use the pixels before display smoothing.

## 1. Evidence trail and independent checks

| Stage | Record |
|---|---|
| [OBS] Prior information | The owner supplied the catalogue brightness, ten DET positions, P5 lead, predicted neighbourhood and potential 61 frames. This was a targeted search. The P1-574 index is pinned to main commit 8d8b9a2 in [config](config/search.json). |
| [OBS] Freeze before target access | ad76a98 on work, based on 5a21b2c. The P1-574 dynamical model and P1-583 adaptations are identified in [family.py](code/family.py). |
| [OBS] Selection and validation | 04eadd9 froze the sole central numerical proposal before target stamps. 25991a1 froze the prediction before 14 October target image retrieval. No 14th data entered selection or subtraction templates. Only this prediction was tested. |
| [OBS] Further epochs | 6600295 specified the season split. fff16bd froze the four-night solution. 270b3f4 specified the 2019 warp test, 235dc5c ancillary checks and 472e1f9 the unsuccessful DECam selection before validation photometry. 17169d8 specified an additional post-hoc injection audit. |
| [STAT] Limits on independence | Holding out a whole night tests a genuinely moving source and the short extrapolation at T09. It does not by itself test a new opposition, measure the chance of linking two different movers or make the prior P5 clue blind. |

### Euclid and P5

[OBS] The Phase 2 input records VIS 24.79. The three Phase 1 stack magnitudes are 24.722, 24.865 and 24.765, mean 24.784. Averaging the separately rounded 24.72, 24.87 and 24.77 gives 24.79. The website quotes the median 24.77. The three stack times span 7.48 h. Ten used 560.52 s DET midpoints cover 8.38 h on 31 December 2023 UTC, grouped 3, 3 and 4 in visits 66342, 66345 and 66348. The fit uses each DET observation once. See [astrometry](results/astrometry.csv), [stack audit](results/consistency.json) and [inventory checks](results/coverage.json).

[OBS] The VIS audit downloaded fresh SCI, RMS and FLG rows by byte range, used T-02 timing, retained bit 24 and rejected other flag bits in the core. Six known-object measurements of 2013 SE106 and 2015 RN280 in 66335 gave offsets within 0.017″. [CALC] Windowed centroids on the ten exposures differ from the archived reference-corrected positions by 7.64 and 7.94 mas RMS in east and north. The additional 66345_0L source has only 24.8 pixels of margin and remains diagnostic. Short frames fail the T-06 stack brightness condition. No additional visit entered the fit. [VIS audit](results/audit.json) · [Pixel measurements](results/vis.json) · [Controls](results/controls.json)

![Long VIS detections including the edge diagnostic and a stack at the P5 sky coordinate](results/vis.png)

[CALC] The GCRS anti-solar fit with T-06 and reference errors reproduces k = 0.002061 ± 0.001524 arcsec h⁻², χ² = 5.61 for 15 degrees of freedom. Inverting k with the archived C gives 51.69 au with highly asymmetric limits 29.72–198.22 au. The curvature is only 1.35 formal standard errors, falling to 1.21 with a shared 10 mas visit term. Fresh long-frame estimates with and without the marginal source give 1.46 and 1.52. The primary dynamical fit accounts for visit correlations.

[OBS] The archived P5 measurement is at 01:32:27.748 UTC on 31 December 2023, score 3.92, implied range 50.651 au and reported blank fraction 0.02. [CALC] Independent native-grid Gaussian filtering of eight 120 s r+i InstCal images at W84 gives a fixed score of 3.56 and a local maximum of 3.68 at (−0.10″, +0.10″). Chronological halves give 2.96 and 2.82, r and i give 2.66 and 3.17. About 3.9% of sampled off-source map pixels meet the fixed value. They are correlated and use a different sampling rule from the original blanks. The known P1-570 control scores 11.44. At the P5 sky position, ten usable VIS images yield a summed aperture statistic of −1.01. [STAT] No strong stationary explanation is apparent there. The original Phase 2 classification remains too faint. P5 did not enter the selection fit, prediction or preferred orbit. [P5 data](results/p5.json)

![P5 control and P1-589, forced and split stacks](results/p5.png)

### Allowed states and actual search

[CALC] The model uses the Euclid observer 500@-680, T09 and W84 topocentres, light time, DE440s and the Sun and four giant planets. Near the 2023 reference time it uses a short Taylor step with solar acceleration. The independent long-step DOP853 and accelerated RK4 sky predictions agree to much better than 0.001″ over the 61 HSC times. They share the state model and ephemeris. DET errors combine T-06, the reference-star term and the 10 mas visit term per coordinate.

[CALC] With zero solar-relative line-of-sight velocity, the Euclid-only dynamical fit gives 42.50 ± 35.01 au. Conditioning on P5 at total coordinate errors of 0.20″ or 0.50″ gives 50.642 ± 0.225 or 50.641 ± 0.560 au. These local errors depend on the association. For the search, range spanned 15–150 au at 1 au spacing plus the two P5-related nodes, velocity −11 to +11 km/s at 0.25 km/s spacing. Refitting four transverse parameters, screening energy and retaining Δχ² ≤ 25 without P5 yielded 2,627 bound sampled centres at 15–77 au. The range grid includes its lower boundary. This is a profile with finite sampling and preliminary energy pruning, without a population prior. [Family](results/family.json)

[CALC] At 2020-10-16 11:00 UTC the stated hypothesis gives (10.697640°, +6.224124°), 3.90″ from the supplied approximation. The linked solution at that same time gives **(10.646437°, +6.214773°)**, about 186″ from the zero-velocity prediction. A narrow aperture around the original pointing would miss this source.

[OBS] The visit index, actual CORR headers and extracted pixels agree on 24 + 24 + 6 + 7 visits, each 150 s, field FSOC02, HSC-r2, 9,150 s in total. DATE-AVG is TAI, converted to UTC. The largest difference from index start plus 75 s is 1.12 s or less. The fit and forced measurements use header times. [CALC] Four search areas start on CCDs 025, 024, 018 and 013, with adjacent CCDs as needed on subsequent nights. An approximate first-exposure corner test places 329/2,627 centres within the footprint union on all three selection nights, at 43–56 au, including 23/35 at 50.65 au. This ignores masks, chip gaps within the bounding approximation, tile combinations and within-night loss. It is neither a probability nor a completeness estimate. Outside this subset substantial allowed space remains. [Geometry and counts](results/summary.json) · [Search code](code/search.py)

![Search footprint, withheld position, displaced controls and orbital degeneracy](results/diagnostics.png)

## 2. HSC search and held-out recovery

[CALC] For each CCD, masked science and variance pixels are filtered with a PSF-scaled difference of Gaussians, calibrated from the header and PSF basis, and sampled on a 0.25″ sky grid. Each sequence uses its own temporal mean to suppress static sky. The short time baselines attenuate real signals. The model and injections include that subtraction. Nightly shifts are rounded to integer pixels for proposals. The central tile uses (−2.30, −1.08)″/h within nights. Heliocentric trial states determine inter-night displacements. We interpolate the family in range and velocity (0.06 au, 0.20 km/s), bin final displacement at 0.20″, and vary the initial sky position independently. The method cannot cover all six-dimensional fits.

[OBS] Known control (308933) 2006 SQ372 has Horizons 3σ uncertainty around 0.12″ at T09. It was recovered using its known motion and scanned position, with minimum nightly proposal score 81.46, no rotated pass, and PSF offsets ≤0.031″. It is brighter (r2 ≈ 22.3) and tests processing, not faint completeness. [Control images](results/control_vet.png) · [Search record](results/scan_test.json)

| [CALC] Tile | Velocity templates | Evaluable peak × template pairs | Forward peaks passing score cuts | Best forward minimum | Highest rotated minimum |
|---|---:|---:|---:|---:|---:|
| Central | 1,545 | 2,546,707 | 1 | 9.04 | 5.18 |
| East | 1,131 | 1,212,655 | 0 | <3 | 3.48 |
| West | 2,051 | 969,314 | 0 | <3 | 3.49 |
| South | 1,720 | 4,856,399 | 6 | 4.52 | 11.23 |

[CALC] Pairs overlap heavily. Central yielded 3,683 first-night maxima. The [frozen proposal](results/shortlist_central.json) scored 37.90, 9.04 and 9.28, joint 32.46 with minimum 9.04. It cleared 7 joint, 4 second and 3 minimum. Forwards and rotations (±20°, ±30°, ±45°) used identical search logic. Some control directions produced many false peaks. The strongest southern rotation lies on structured bright residuals and incomplete coverage. The six lower-ranked southern leads include mask losses, background structure and some numerically acceptable coarse orbit fits. They did not outrank the central lead and received no independent test. They remain unresolved as individual features. [Comparison stamps](results/comparisons.png) · [Counts and half samples](results/proposal_checks.json) · [Southern leads](results/shortlist_south.json)

[OBS] The nightly positions below come from fits to differences using the same temporal subtraction on the model. The scores are robustly normalized forced statistics at each input trajectory. Whole and interleaved-half templates are disjoint between nights and recomputed within each half. The quoted r2 is approximate AB from the header calibration. No colour conversion is assumed.

| UTC mean in October 2020 | CCD | Frames positive / used | RA (°) | Dec (°) | Score | Odd / even | Width / PSF | r2 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| **14 12:14:52.60** | 019 | 24/24 | 10.67717557 | +6.22922018 | **35.05** | 25.99 / 26.72 | 1.028 | 24.53 |
| 15 12:18:32.21 | 025 | 24/24 | 10.66132469 | +6.22177964 | 43.54 | 30.90 / 32.07 | 0.996 | 24.60 |
| 16 13:15:20.22 | 025 | 6/6 | 10.64494049 | +6.21407715 | 9.68 | 6.54 / 7.15 | 0.868 | 24.87 |
| 17 10:50:28.48 | 024 | 7/7 | 10.63085379 | +6.20742526 | 10.11 | 6.64 / 7.62 | 1.034 | 24.53 |

[CALC] The [training fit](results/fit_train.json) has χ² = 5.75 for 20 degrees of freedom, maximum whitened coordinate 1.24. The [prediction](results/prediction.json) at the index-based mean 14 October 12:14:51.656 UTC was (10.67719139°, +6.22921681°). At the actual mean, 0.95 s later, it was (10.67719121°, +6.22921673°). The measured displacement was (−0.0560″, +0.0124″), 0.0573″ total and 0.21 in the error metric including the 0.25″ floor. Expected and measured east/north rates were (−2.3971, −1.1177) and (−2.3922, −1.1303)″/h. Their vector difference of 0.0135″/h passes 0.3″/h. [Validation](results/validation.json) · [Held-out measurements](results/hold.json) · [Training](results/training.json)

[STAT] The score was evaluated without recentering. Of the first 793 offset draws, 293 lacked sufficient valid coverage. None of the first 500 evaluable tracks displaced by 5–120″ scored as high, giving the pre-specified local add-one fraction 1/501. Noise normalization uses the larger pool of evaluable draws. Negative and positive tails are broad. The comparison is conditional on this field, motion and selection, without a global false-alarm probability.

[OBS] At the four nightly locations, ten of twelve off-diagonal stacks allow a fixed-sky comparison. The highest off-night central score is 2.07. A neighbouring background source on 17 October matters, with a 0.066″ shift between direct and temporally subtracted fits. No stationary source explains the full moving sequence. The 16th free rate differs by about 0.34″/h in declination on a short baseline. The frozen rate test applies to the 14th. The much better constrained full-sequence motion and the interleaved detections support the identification. [Fixed sky](results/static.png) · [Values and gaps](results/static.json)

### Injections and losses

| [CALC] r2 | Original fixed-motion recovery / 36 | Mask or edge | Other losses | Post-hoc unknown-motion recovery / 36 | Mask or edge | Other losses |
|---|---:|---:|---:|---:|---:|---:|
| 24.8 | 21 | 15 | 0 | 22 | 14 | 0 |
| 25.3 | 25 | 11 | 0 | 21 | 15 | 0 |
| 25.8 | 13 | 18 | 5 | 15 | 14 | 7 |

[CALC] The [original injections](results/injections.json) sample a local lattice with jitter, one representative motion and a 0.6″ recovery radius. The centre loss label requires a missing sample under an all-frame mean. At 25.8 three additional cases missed joint or second-night cuts and one each missed the 16th or 17th. [CALC, post hoc] The [independent-velocity audit](results/blind_inject.json) drew from 220 local motions, searched all 1,545, and required the top velocity at a selected peak to match the input within 0.6″ on each night. Seven additional faint sources missed score cuts. Neither suite recovered any of the 108 uninjected counterparts. [STAT] The two lattices, mask rules and noise windows differ. They use ideal Gaussian sources without additional shot noise and test proposals, excluding subsequent human vetting, orbit fitting and validation. They do not supply an all-sky detection efficiency.

## 3. Orbit conditional on the association

[CALC] The six-parameter least-squares fit uses ten VIS positions plus four HSC nightly centroids with 0.08″ per coordinate, no P5 and no ITF positions. [Full state, formal covariance and residuals](results/fit_link.json) · [Observation table](results/astrometry.csv) · [Profile](results/profile.json) · [Sensitivity](results/sensitivity.json)

| Quantity at JD 2460309.578226505 TDB | Nominal | Local linear error | Extent on profile at Δχ² ≤ 1 |
|---|---:|---:|---:|
| Line-of-sight range (au) | 50.557 | 0.482 | 50.08–51.04 |
| Solar-relative velocity along sightline (km/s) | +1.812 | 0.787 | +1.03 to +2.61 |
| Heliocentric semimajor axis (au) | 56.30 | 11.30 | 48.48–74.29 |
| Eccentricity | 0.439 | 0.175 | 0.269–0.618 |
| Inclination (°) | 12.213 | 0.042 | 12.172–12.255 |
| Perihelion (au) | 31.56 | 3.52 | 28.36–35.43 |

[CALC] Elements are heliocentric osculating in the J2000 ecliptic, with Ω = 199.271°, ω = 72.533°, M = 52.300° at the tabulated epoch. The fitted range parameter is the projection from the first Euclid observer position along the initial line of sight. It differs from the Sun-object distance. The barycentric ICRF state uses au and au/day. For the fit coordinates p, the first four are tangent position and velocity coefficients referenced to 43 au as in the P1-574 model. [Family adapter](code/family.py) · [Elements and profile](code/link.py)

[STAT] χ² = 5.94 for 22 degrees of freedom, maximum whitened residual 1.20. The largest nightly HSC coordinate residual is 0.031″. The residuals are unusually small (formal lower tail 0.00027 under an ideal independent Gaussian fit). Conservative floors, selection and correlations make the formal statistic difficult to interpret. Errors were not shrunk by the reduced χ². The profile fixes the radial component and refits the other five parameters. Its extents are conditional, not simultaneous confidence limits. At Δχ² ≤ 4 the profile spans a ≈ 45–130 au and e ≈ 0.13–0.80. The far tail even reaches unbound states. A unique dynamical classification would be premature.

[CALC] The no-P5 solution predicts the archived peak to 0.123″. Including it at 0.20″ gives a = 58.06 au. Doubling HSC errors gives 53.36 au, increasing the VIS common term to 25 mas gives 60.73 au. Dropping one HSC night at a time gives 53.68–56.33 au. [CALC, post hoc] Compact field sources relative to the first exposure on 14 October show median nightly offsets of up to 0.022″ per coordinate. The known control lacks sufficient shared stars on its last night. A relative correction to the target gives 55.84 au. Direct HSC centroids give 57.70, free-rate centroids 58.02, fresh raw-WCS VIS centroids 57.46 and direct HSC plus fresh VIS 58.98 au. The same pixels and errors are reused. These comparisons test sensitivity, without an absolute Gaia calibration. [Registration](results/registration.json) · [Alternate fits](results/alternates.json)

[CALC] The [archive targeting table](results/epochs.csv) gives T09 positions for the 16th of August through December at 11 UTC each year, 2003–2026. It reports linear principal-axis standard errors in arcsec and sampled Δχ² ≤ 4 offsets projected onto the major direction, PA east of north. These are planning calculations only. Recompute the full curve at the actual exposure time and site. On 16 October 2021 the formal major error is about 16″, versus 247″ by October 2026.

## 4. Catalogue and tracklet tests

[OBS] The 22 December 2026 [MPC ITF snapshot](results/MANIFEST.json) contains 8,941,777 lines. The fixed-width parser recovers the five H200024 control positions and 2.58″/h motion. The coarse pass skipped 57,528 unparsed or out-of-window lines. It sampled 598 trial states and examined 16,375 tracklet groups with baselines ≥8 min and rates ≤12″/h after positional prefiltering. At ≤1.5° separation, the velocity tolerance was half the predicted speed plus 0.15″/h. There were 1,300 leads including the forced control. [Initial rows](results/itf.json)

[CALC] Of those, 21 code 273 groups were set aside from ground fits. The separate satellite screen compared 2,203 December records with the VIS track near the observation, nearest ESP06Fk at 100.94″. Ground fits used station coordinates and 0.30″ per axis. 1,098 of 1,279 fast fits reported convergence. The loose numeric screen retained 138 trials, including two unconverged, before brightness and independent confirmation requirements. This demonstrates the ambiguity of isolated tracklet fits. The particularly tempting MB22239 at station 695 on 21 September 2000, R ≈ 23.1, gave χ² = 6.48 with VIS alone and 20.63 with VIS and P5 at 0.20″. With the four HSC measurements the best sampled profile node is about 1,787″ away, and a joint refit gives χ² above 490,000. No such lead is adopted. [Ground fits](results/link_itf.json) · [Screen](results/screen.json)

[CALC] A second sweep discarded the coarse speed filter and used the four-night orbit family for 1995–2026. Of 8,884,096 parsed optical records, 252 near the sampled curve were within 300″ after the code 273 exclusion. The closest, P104ayP, was 8.38″ away at a profile point in 2012, magnitude 21.3. Ten same-night groups within 45″ with ≥8 min span were refitted. The smallest χ² was 421.05 (PFQV22C). [Post-link sweep](results/recheck.json) · [Ancillary refits](results/consistency.json). Retrying 70 unconverged fast joint fits among the original 138 leads recovered convergence in 57, all poor. Thirteen remain numerically unresolved. Their positions are far from the sampled curve. [Retries](results/itf_retry.json)

[CALC] A first-pass two-body propagation of 10,376 MPC Distant records recovered 2013 SE106 within 19.1″ and 308933 within 95.6″. No entry lies within the 600″ triage radius at the P5 or four HSC epochs. SkyBoT recovers 308933 within 0.067″. Its nearest HSC entries are 240.9″, 414.5″, 305.1″ (successful retry) and 224.7″ away. At P5, 2019 UZ149 is 65.0″ away, has very large uncertainty and motion (+26.53, +27.35)″/h. JPL SB Identification returned 2002 QN104 at 310.6″ in the 16 October second pass, also incompatible in rate. [Distant screen](results/distant.json) · [SkyBoT](results/sky_check.json) · [Service replies](results/identity.json)

[STAT] No reliable K-02 identification was found. This cannot establish novelty. Coarse ephemerides, weak orbits, time-variable catalogues, missing designations, station and time grouping, interpolation, finite search widths and convergence failures limit exclusion.

## 5. Additional archive search

### HSC

[OBS] The 2 October 2019 lead arose from real r2 warps at other coordinates. The central 70″ half-width request returned 109 warps from August 2016 and October 2020, none from the desired date. One 110″ flank returned the same epochs. The other failed with HTTP 503. An independent header audit of all 231 listed HSC-R2 visits in directory 02831 put the nearest boresight 1.125° from the sampled profile, outside the roughly 0.75° HSC field radius. [STAT] There is no usable 2019 test there. No inference follows about unrelated programmes. [Boresights](results/bores.json) · [Probe results](results/hsc_other.json) · [Flanks](results/wings.json) · [Empty test](results/warp_2019.json)

[CALC] The separate warp control recovered 308933 in the 15 October 2020 sequence using 23 frames. Its score of 58.2 is clipped into a plateau. The nominal and s = −0.76 maxima tie. Ninety offset curves are wholly unavailable. The raw stored add-one value therefore has no inferential use. [Control](results/warp_control.json)

[OBS] Of 31 small additional HSCLA probes, 17 returned images after retries, from mismatched dates or the vicinity of the known 2020 sequence, and 14 returned 404. Twenty PDR3 wide cutout requests returned 404. None supplies another epoch. All 39 annual CADC HSC and MegaPrime TAP requests returned 503, as did the four SMOKA service and observation-log probes. These failures leave the coverage unknown, particularly for Subaru after 2020. [Additional probes](results/extra_epochs.json) · [SMOKA](results/smoka.json) · [Query failures](results/MANIFEST.json)

### DECam

[OBS] The NOIRLab 2012–2026 pointings search returned metadata for all 15 years. The [training-based window](results/window_train.json) includes 418 product rows within the 1.16° prefilter. The independent search used a nominal 1.10° cut, griz exposures ≥35 s, one reprocessing per midpoint, and excluded the P5 proposal. A pointing does not imply a usable CCD. The chronological cuts use local caldat.

[CALC] A one-dimensional scan evaluates 1,721 points over s = ±3.44 with the four-night covariance direction and refitted radial profile. Five of the 87 coarse nodes are unbound. Pixel samples at interpolated coordinates are filtered and clipped to ±4 per visit, with griz weights 0.45, 1, 1, 0.55. The stack is centred and scaled on 500 perpendicular offset scans. A valid group needs five samples and at least half the local median coverage. These scores are subject to static contamination, correlated noise and variable depth. The CCD retrieval pad is capped at 195″ around the training prediction, which greatly undersamples some early, broad profiles. No extension non-detection is a photometric exclusion.

| [CALC] Window | Jobs / frames usable somewhere / samples at s = 0 | Nominal joint score | Maximum over s | Outcome |
|---|---:|---:|---:|---|
| [2014–18](results/extension_old.json) | 26 / 17 / 12 | −2.37 | 3.66 | No passing pre-2017 and 2017–18 pair. Earlier part has only four samples at the peak. |
| [2022–Jan 2024](results/extension_recent.json) | 84 / 82 / 61 | 0.16 | 1.87 | No pair meets joint ≥7 and both ≥3. No selected orbit. |
| [Oct 2024–Jan 2025](results/extension_validation.json) | 45 / 44 / 40 | 0.20 | 4.23 | Nominal halves 0.63 and −0.35. Fixed add-one fraction 0.373. |
| [June 2025](results/extension_late.json) | 4 / 4 / 0 | gap | 8.21 | Ancillary three-frame minimum only. Static contamination. |

![Seasonal profiles with the forced location marked on the third panel](results/extension.png)

[STAT] Neither paired search qualified. The paired add-one statistic is 1 in each, since no track cleared all score gates. Fixed tails stored at selected maxima cannot be used as discovery probabilities. [CALC, post hoc] The highest reserved-season score occurs at s = +0.168 with half scores 4.28 and 1.90. Six of 500 translated scan maxima reach it, giving 7/501 with the add-one correction. Older and recent joint scores there are −2.25 and −0.73. The pre-specified diagnostic at s = 0 fails, and scanning the reserved data cannot rescue the linkage at a new epoch.

[OBS] The additional P5 images at the no-P5 prediction give scores 0.37 for the three UTC 30 December stripe r visits, 1.90 for four g and 4.00 for fifteen z on 31 December. The numbers of displaced tracks at least as high are 171, 26 and 12 of 500. The 2013 SE106 control at Horizons positions scores 2.08, 3.23 and 8.34 respectively. [STAT] The z result is compatible with the source but has appreciable background contamination. Neither the extra filters nor the preceding night justify adding astrometry. [Auxiliary data](results/aux_phot.json)

[CALC, post hoc] The four 50 s r exposures on 3 June 2025 have no valid nominal samples. A gap in the retrieved detectors cannot exclude the target. Two peaks frozen at 124962d have scores 8.21 and 6.82. Of 500 offset scan maxima, 101 and 145 respectively are at least as high. The fitted first-to-last centroid shifts are 0.26″ and 0.47″ versus expected motion of 1.30″ and 1.24″. Legacy Surveys DR10 r images show bright sources at both positions. The comparison on 2013 SE106 used four short-spaced z images with only 0.014″ expected motion and noisy centroids. It checks the display, with no sensitivity to such small motion. [STAT] Fixed-sky contamination readily explains both June peaks. No June position is used. [Audit](results/june.json)

![Four exposures shown in a fixed sky frame alongside Legacy Surveys reference images](results/june.png)

## 6. Limitations, reproducibility and status

[OBS] The original and amended tests are retained, including failed queries and blank-control failures. The warp timeout was increased after slow responses, small probes were retried serially, and an undefined time array in the first CSV export was fixed without changing the fitted data. Technical changes, numerical selections and post-hoc checks are documented in the [protocol](PROTOCOL.md) and commit history. The earliest logged request is at 13:16:04 UTC after the 13:15:28 freeze. The first withheld CORR response request is at 13:30:43 UTC after the 13:30:37 prediction commit. The 1,625 logged products and requests include 1,547 completed responses and 78 unresolved requests. The [manifest](results/MANIFEST.json) records failed attempts even where a retry later succeeded. The [private local snapshot inventory](results/snapshot.json) identifies mutable metadata and catalogue records saved outside git. No external data repository was created.

[STAT] The strongest result is repeatable point-source motion in 61 real exposures and agreement with the held-out position, together with a six-parameter orbit fitting the separate Euclid observations. The search was targeted and partial. The independent evidence is insufficient to assign a unique dynamical class, establish priority or exclude every previously known object. A further well-separated epoch with calibrated astrometry, preferably away from the same background structure, would most improve the radial constraint. [HYP] The 2021 and 2022 Subaru archives warrant renewed attention if their pointing logs become accessible. The study updates [status](../../docs/STATUS.md) and [Q-13](../../docs/OPEN_ISSUES.md), with no change to global constraints or the survey catalogue.

## Data acknowledgements

This work uses ESA Euclid data processed by the Euclid Consortium and distributed through NASA/IPAC IRSA. It uses DECam data from the Víctor M. Blanco 4 m Telescope at CTIO, including DES and other survey exposures, accessed through the Astro Data Archive at NSF NOIRLab, operated by AURA under a cooperative agreement with the NSF. We acknowledge the DES Collaboration, the DESI Legacy Imaging Surveys and their [data providers and funding institutions](https://www.legacysurvey.org/acknowledgment/), NASA/JPL Horizons, DE440s and SB Identification, IMCCE SkyBoT, the IAU Minor Planet Center, and the archive services of CADC and NAOJ. The exposure lists preserve programme IDs. Python calculations use Astropy, SEP, NumPy, SciPy, fitsio and Matplotlib.

This work is based in part on data from the Hyper Suprime-Cam Legacy Archive (HSCLA), which is operated by the Subaru Telescope. The original data in HSCLA was collected at the Subaru Telescope and retrieved from the HSC data archive system, which is operated by the Subaru Telescope and Astronomy Data Center at the National Astronomical Observatory of Japan. The Subaru Telescope is honored and grateful for the opportunity of observing the Universe from Maunakea, which has cultural, historical and natural significance in Hawaii. This work makes use of software developed for the Vera C. Rubin Observatory. We thank the observatory for making its code available as free software. [HSCLA acknowledgement](https://hscla.mtk.nao.ac.jp/doc/acknowledgement-hscla2020/)
