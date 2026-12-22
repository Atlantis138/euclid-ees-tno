# Current scientific status

Assessment updated 22 December 2026. See the [survey results](RESULTS.md), [P1-574 observations](P1-574.md) and [methods](METHODS.md) for the measurements behind this summary.

## Survey and follow-up

| Topic | Status | Details |
|---|---|---|
| Euclid survey | **Complete.** 565 unidentified candidates plus 21 known TNOs over 16.01 deg², VIS ≲ 26.5 | `RESULTS.md §3` |
| Sample purity | **[STAT]** NISP purity is about 1 in the two valid bins (24.5–25, 25.5–26). Null-test chance tracks are about 0.25 for the whole survey | `RESULTS.md §4` |
| Individual candidates | **None confirmed.** Grades: A 0 / B 195 / C 370. DECam recovered 2 of 6 controls, leaving candidate matches doubtful | `RESULTS.md §4` |
| Surface density | **[STAT]** N(<25) = 7.0 ± 0.7 and N(<26) = 27.5 ± 1.4 deg⁻². The slope matches the literature. Not corrected for spike losses | `RESULTS.md §3` |
| Distances | **[CALC]** 86 candidates with ≥ 3σ curvature, 24–59 AU (±25 %). Selection biases them low | `RESULTS.md §3` |
| P1-574 survey grade | C reflects the limited sensitivity of the survey tests at this brightness. The targeted observations are assessed separately below. | [Epoch record](P1-574.md) |
| Phase 0 candidates (#1–#22) | Superseded: Phase 1 found all 23 tracks again independently (≤ 0.12″) under P1 names, and 2 of the 18 candidates were then rejected by rule 2 (bright star). Phase 0 statuses stay in `EXT_REPORT.md` | `RESULTS.md §1–2` |

## P1-599

[Archival search](../studies/2026-12-22-p1599/REPORT.md) · [October images](../studies/2026-12-22-p1599/results/T+0_69.png) · [Season stacks](../studies/2026-12-22-p1599/results/seasons.png)

**[STAT] P1-599 remains an unconfirmed grade B candidate.** [OBS] One 2019 October 2 Subaru mover has compatible astrometry. The November g holdout and original DECam seasonal tests failed. [STAT] Adding a retrospectively selected 2017 R2 source leads to a common peak in older and later DECam data. With one processing duplicate removed the later score is 5.85, higher than 500 displaced maxima and below the registered 7. A separate eight-frame Y test was negative. [HYP] The conditional solution near a = 47.67 au, e = 0.134 and i = 1.17° is a pointing hypothesis. A secure 2013–25 arc and the small formal errors are not established. Phase 2 stays doubtful. See R-16.

[Follow-up search](../studies/2026-12-22-p1599-extension/REPORT.md) · [Orbit grid](../studies/2026-12-22-p1599-extension/results/grid.png) · [Image stacks](../studies/2026-12-22-p1599-extension/results/seasons.png)

[CALC, post hoc] With all 2017 data excluded from the fit and ranking, the joint VIS + October + archival DECam search predicts the selected August 2017 position to 0.086″. Its score is 7.84 and the withheld DECam score is 4.25. [STAT] The older images and selection history were known. Resampling dates gives 48 misses above 1″ in 300 trials. The recent-only winner fails to predict earlier DECam, and new PS1 and DECam exposures fail the registered tests. [HYP] The 47.67 au branch remains useful for pointing. No new historical epoch is adopted.

## P1-589

[Four-night Subaru linkage](../studies/2026-12-22-p1589/REPORT.md) · [Nightly and VIS astrometry](../studies/2026-12-22-p1589/results/astrometry.csv)

**[STAT] The 2020 HSC source and 2023 Euclid arc have closely matching motion under a common orbit. P1-589 remains an unconfirmed candidate, survey grade B.** [OBS] A moving source appears in 61 HSC-r2 exposures on 14–17 October 2020. [CALC] Ten Euclid DET positions plus the last three HSC nights predicted the first night to 0.057″. Predicting with the last three HSC nights and local reflex motion alone gives misses of 0.021–0.083″ over the feasible distance grid. [STAT] That holdout chiefly validates the HSC motion. The [cross-arc audit](../studies/2026-12-22-p1589-audit/REPORT.md) finds two-way rate consistency and quantifies sensitivity to unrelated movers under explicit population assumptions. It does not give global identification odds.

[CALC] The conditional 3.211-year fit without DECam gives a 2023 line-of-sight range of 50.56 au, a = 56.3 au, e = 0.439 and i = 12.21°. The Δχ² ≤ 1 radial profile spans a = 48.5–74.3 au. [OBS] A retrospective reanalysis of three DECam seasons found a joint score of 7.16. Removing a date affected by a bright background source lowers it to 6.51. Two of three omitted-season scores fall below 3. [STAT] This remains an exploratory lead. No further astrometry or reliable known-object or ITF match was adopted. See [R-15 and Q-13](OPEN_ISSUES.md).

## P1-583

[Euclid VIS audit](../studies/2026-12-12-p1583-vis/REPORT.md) [OBS] adds multi-frame leads in 66341 and 66344 and a single late lead in 66347. [CALC, post hoc] A 14-frame diagnostic fit suggests 32 AU, compatible with the doubtful DECam association. No adopted distance or grade change.

[Targeted linkage search](../studies/2026-12-12-p1583-link/REPORT.md) [CALC] gives a conditional zero-radial-speed range of 34.37 AU with the doubtful P5 association. [OBS] No secure additional night. H451856 passes loose lead thresholds but strains the short arc and lacks support in Oct 2 Subaru data. [STAT] No paired passing track in the seven sampled Subaru tile pairs. No grade change.

## P1-574

**The evidence strongly supports the association with H200024.** P1-574 remains an unconfirmed candidate. The project has made no MPC submission.

1. **Prediction.** Subaru detected a moving source over four nights in October 2020. The predicted and measured positions on the withheld night agree to 0.023″. An independent reduction recovered the same track. Its original statistical test gave weak support and its stronger result is post hoc.
2. **Earlier observations.** Two analyses support CFHT 2017 and DES 2016–2018, with weak, post-hoc DES support in the independent reduction. The DES photometry remains inconsistent. CFHT 2004 has insufficient evidence (blank p ≈ 0.08), and 2003 is unsupported.
3. **Adopted solution [CALC].** The 2016–2023 fit includes DES 2016/2018, Subaru 2020, Euclid and an exploratory DECam position in 2023. It excludes CFHT 2017 and H200024. Conditional on the linkage and astrometric errors, a = 43.077 ± 0.006 AU, e = 0.0377 ± 0.0001 and i = 0.506°. The disputed 2004 epoch drives the smaller uncertainties of the extended solution.

### Independent test with Subaru in 2019

| Evidence | Result |
|---|---|
| [Catalogue search](../studies/2026-12-11-p1574-identity-precheck/REPORT.md) | A third party reported five Subaru T09 positions on 1 November as MPC isolated tracklet H200024 (g ≈ 24.4–25.4). The initial 2020–2023 prediction differed by 9″ along track, with measured and predicted rates of 2.58 and 2.53″/h. The adopted orbit gives a 0.10″ offset in a post-hoc comparison. The submitter remains unidentified. |
| [HSC-SSP PDR3 images](../studies/2026-12-11-p1574-h200024/REPORT.md) [OBS] | All six 150 s g visits show a moving source within 0.28″ (S/N 4.2–6.1, g ≈ 25.0–25.4), including unreported visit 190194. October 2 r images show no static counterpart. |
| Chance alignment [STAT] | The estimated probability of an unrelated tracklet matching position and motion that night is ≈3 × 10⁻⁴. This estimate applies to that comparison alone. |
| [Refit](../studies/2026-12-11-p1574-refit-2019/REPORT.md) [CALC] | The original solution reproduced exactly. Adding the five positions gives Δχ² = 3.4 for ten coordinates, maximum residual 1.2σ and shifts ≤0.56σ. The comparison solution gives a = 43.0799 ± 0.0046 AU, e = 0.03775 ± 0.00006 and i = 0.5064°. |

## Coverage and non-detections

No designated or numbered object matched at the checked epochs in 2016–2026. The CFHT 2004 JPL query timed out.
The [Rubin search](../studies/2026-12-11-p1574-rubin-check/REPORT.md) found no public counterpart under the revised test. The first two Fink control checks were inconclusive. A post-hoc check found no alerts in the region, so this search had no sensitivity there.
DP1 and DP2 fields were ≥22° away. Seven July 2025 LSSTCam visits were too shallow (best r depth 23.8 at 5σ versus r ≈ 24.3). No X05 tracklet lay within 1°. The SkyBoT match 2025 MA127 is a main-belt asteroid.
An independent detection remains plausible [HYP] given that 28% of 2026 r visits reach this brightness.

## Reading the evidence

**[OBS]** denotes an observation, **[CALC]** a model calculation, **[STAT]** a statistical inference and **[HYP]** an interpretation.
NISP does not measure motion. The DECam candidate matches remain doubtful because known-object recovery was low.
Heavy-tailed background residuals prevent direct conversion of peak S/N to a global false-alarm probability.

[Illustrated brief](../brief/Peng_2026_Euclid-EES_slow-movers_P1-574.pdf) · [Original supplement](../brief/supplement/) · [Later addendum and draft astrometry](../brief/supplement_addendum/) · [Outstanding questions](OPEN_ISSUES.md)
