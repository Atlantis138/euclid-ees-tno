# Current scientific status

Assessment as of 12 December 2026. See the [survey results](RESULTS.md), [P1-574 observations](P1-574.md) and [methods](METHODS.md) for the measurements behind this summary.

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

## P1-574

**The evidence strongly supports the association with H200024.** P1-574 remains an unconfirmed candidate. The project has made no MPC submission.

1. **Prediction.** Subaru detected a moving source over four nights in October 2020. The predicted and measured positions on the withheld night agree to 0.023″. An independent reduction recovered the same track. Its original statistical test gave weak support and its stronger result is post hoc.
2. **Earlier observations.** Two analyses support CFHT 2017 and DES 2016–2018, with weak, post-hoc DES support in the independent reduction. A [forced-photometry study](../studies/2026-12-12-p1574-photometry/REPORT.md) traced the DES photometric disagreement to a sign error in the review code; on a common calibration, DES agrees with DECam 2023 (H_r 7.49 ± 0.09 vs 7.62 ± 0.14), and a [re-measurement of the Subaru 2020 frames](../studies/2026-12-12-p1574-subaru-photometry/REPORT.md) on the same calibration gives H_r 7.84 ± 0.02, which agrees with DES within the frozen rule (R-03 resolved). The nights differ by up to 0.34 mag, possibly from rotation (Q-13). CFHT 2004 has insufficient evidence (review blank p ≈ 0.08). A [conditional 2010 extension](../studies/2026-12-12-p1574-cfht2004/REPORT.md) narrows the 2004 prediction but fails the fixed-position test. Cross-night agreement at a displaced position is exploratory. CFHT 2003 is unsupported.
3. **[Adopted solution B](../orbits/p1574.json) [CALC], 12 December 2026.** The 2016–2023 fit includes DES 2016/2018, the five reported H200024 positions from Subaru in 2019, Subaru 2020, Euclid and an exploratory DECam position in 2023. No CFHT positions enter B. Conditional on the linkage and astrometric errors, a = 43.0799 ± 0.0046 AU, e = 0.037746 ± 0.000056 and i = 0.50638°. The disputed 2004 epoch drives the smaller uncertainties of the extended solution.

### Independent test with Subaru in 2019

| Evidence | Result |
|---|---|
| [Catalogue search](../studies/2026-12-11-p1574-identity-precheck/REPORT.md) | A third party reported five Subaru T09 positions on 1 November as MPC isolated tracklet H200024 (g ≈ 24.4–25.4). The initial 2020–2023 prediction differed by 9″ along track, with measured and predicted rates of 2.58 and 2.53″/h. The original solution A gave a 0.10″ offset in a post-hoc comparison. The submitter remains unidentified. |
| [HSC-SSP PDR3 images](../studies/2026-12-11-p1574-h200024/REPORT.md) [OBS] | All six 150 s g visits show a moving source within 0.28″ (S/N 4.2–6.1, g ≈ 25.0–25.4), including unreported visit 190194. October 2 r images show no static counterpart. |
| Chance alignment [STAT] | The estimated probability of an unrelated tracklet matching position and motion that night is ≈3 × 10⁻⁴. This estimate applies to that comparison alone. |
| [Refit](../studies/2026-12-11-p1574-refit-2019/REPORT.md) [CALC] | The original solution reproduced exactly. Adding the five positions gives Δχ² = 3.4 for ten coordinates, maximum residual 1.2σ and shifts ≤0.56σ. The now adopted solution B gives a = 43.0799 ± 0.0046 AU, e = 0.03775 ± 0.00006 and i = 0.5064°. |

### Prediction of the 2023 Euclid positions without Euclid

[CALC] An [exploratory check](../studies/2026-12-12-p1574-backcast-2023/REPORT.md) leaves out the 2023 data. DES 2016/2018, the 2019 tracklet and Subaru 2020 predict the mean Euclid position within 0.34″ (0.66σ of a 0.54″ × 0.11″ ellipse) and its rate within about 1%. The 2019 and 2020 data alone confine 2023 to a line 0.31″ wide, which Euclid lies 0.18″ from. A single opposition (2019 or 2020 alone) does not constrain 2023. Because the earlier epochs were found near orbits that used Euclid, this tests consistency rather than independence.

### Euclid-agnostic search of the 2020 corridor

[OBS] An [Euclid-agnostic search](../studies/2026-12-12-p1574-blind-2020/REPORT.md) covered the whole 2020 corridor, including the outer tiles unavailable in 2020. It recovered P1-574 without Euclid input. Its registered compatibility test failed because the criterion was too strict ("not recovered"). Its catalogue is dominated by false links (real 1 276, scrambled 1 297). A post-hoc criterion finds P1-574 and one faint mover X (r ≈ 25.5, same rate, detected on 14–16 Oct but not on 17 Oct). X is about 1.2 mag fainter than the Euclid source and would need a ≈ 141 AU, so P1-574 remains the only consistent counterpart [HYP, post hoc] (Q-14).

### Conditional orbit comparisons and early search

[CALC] [Four fits and 1999–2015 archive search](../studies/2026-12-12-p1574-early-search/REPORT.md) reproduce the original A fit. Adding H200024 and the provisional 2010 normal point to A narrows the September 2004 major-axis uncertainty from 1.68″ to 0.40″. [STAT] No additional epoch passes the fixed criteria. A single 2006 image contains a pixel spike and a nearby residual. The 2015 signal weakens after template subtraction. Incomplete Suprime-Cam coverage and low recovery limit the search. The 2010 extension remains exploratory.

## Coverage and non-detections

[CALC] [CFHT 2010 audit](../studies/2026-12-12-p1574-cfht2010/REPORT.md) found 16–26″ header errors. Four corrected frames give joint S/N 9.84 (post hoc). The original null cannot constrain brightness. R-08 is resolved. The [Gaia and injection checks](../studies/2026-12-12-p1574-cfht2010-validation/REPORT.md) reproduce the signal (S/N 10.39). Later imaging disfavors a constant source as bright as i=23.66. Motion is favored in a post-hoc comparison. The single night stays outside the orbit.


No designated or numbered object matched at the checked epochs in 2016–2026. The CFHT 2004 JPL query timed out.
The [Rubin search](../studies/2026-12-11-p1574-rubin-check/REPORT.md) found no public counterpart under the revised test. The first two Fink control checks were inconclusive. A post-hoc check found no alerts in the region, so this search had no sensitivity there.
DP1 and DP2 fields were ≥22° away. Seven July 2025 LSSTCam visits were too shallow (best r depth 23.8 at 5σ versus r ≈ 24.3). No X05 tracklet lay within 1°. The SkyBoT match 2025 MA127 is a main-belt asteroid.
An independent detection remains plausible [HYP] given that 28% of 2026 r visits reach this brightness.

## Reading the evidence

**[OBS]** denotes an observation, **[CALC]** a model calculation, **[STAT]** a statistical inference and **[HYP]** an interpretation.
NISP does not measure motion. The DECam candidate matches remain doubtful because known-object recovery was low.
Heavy-tailed background residuals prevent direct conversion of peak S/N to a global false-alarm probability.

[Illustrated brief](../brief/Peng_2026_Euclid-EES_slow-movers_P1-574.pdf) · [Original supplement](../brief/supplement/) · [Later addendum and draft astrometry](../brief/supplement_addendum/) · [Outstanding questions](OPEN_ISSUES.md)
