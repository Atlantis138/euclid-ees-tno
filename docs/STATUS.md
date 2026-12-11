# Current scientific status

As of migration on 2026-12-11. Update this file whenever a study changes what we believe, and
link the study. This page is the single place where "what we currently think" is written.

## Evidence labels (use them in every new document)

| Label | Meaning | Example |
|---|---|---|
| **[OBS]** observational fact | What a detector or catalogue recorded, under stated processing | "S/N 26.1 at the predicted position in 22 HSC exposures" |
| **[CALC]** computed result | Deterministic output of a model applied to observations | "orbit fit gives a = 43.08 AU" |
| **[STAT]** statistical inference | A claim whose strength depends on a null, blank or injection model | "blank p = 1.5×10⁻⁴ (post hoc)" |
| **[HYP]** hypothesis | An interpretation that goes beyond the above | "a cold-classical Kuiper-belt object" |

## Headline status

| Topic | Status | Details |
|---|---|---|
| Euclid EES TNO survey (Phase 1) | **Complete.** 565 unidentified candidates plus 21 known TNOs over 16.01 deg², VIS ≲ 26.5 | `RESULTS.md §3` |
| Candidate reality, population level | **[STAT]** NISP purity is about 1 in the two valid bins (24.5–25, 25.5–26). Null-test chance tracks are about 0.25 for the whole survey | `RESULTS.md §4` |
| Candidate reality, individual | **None confirmed.** Grades: A 0 / B 195 / C 370. The DECam gate failed, so the DECam results are only "doubtful" | `RESULTS.md §4` |
| Surface density | **[STAT]** N(<25) = 7.0 ± 0.7 and N(<26) = 27.5 ± 1.4 deg⁻². The slope matches the literature. Not corrected for spike losses | `RESULTS.md §3` |
| Distances | **[CALC]** 86 candidates with ≥ 3σ curvature, 24–59 AU (±25 %). Selection biases them low | `RESULTS.md §3` |
| **P1-574** | **Unconfirmed candidate.** Strong evidence for a real moving object in 2020 (Subaru, including a frozen out-of-sample night, independently re-measured by the review) and 2023. **Claimed arc: 2016–2023** (owner decision, R-02): supported by two analyses, though the review's DES support is post hoc. 2004 is disputed and not claimed; 2003 is not supported. Orbit from the 2016–2023 fit: a = 43.077 ± 0.006 AU, e = 0.0377 ± 0.0001, i = 0.506° **[CALC, conditional on the linkage]** | `P1-574.md` |
| **P1-574 identity pre-check** (2026-12-11) | **Frozen verdict: possible MPC unlinked observations.** An isolated tracklet in the MPC ITF, `H200024` (Subaru T09, 2019-11-01, 5 obs, g ≈ 24.4–25.4), submitted by a third party from images the project never used, matches the frozen 2020–2023 prediction (9″ along-track, rate 2.58 vs 2.53″/h). **Post hoc:** the archived 2016–2023 orbit predicts it to 0.10″ **[CALC]**. Interpretation **[HYP]**: likely P1-574, which would be independent support for the object and the linkage, and it means the object is already in the MPC's unlinked data under someone else's observations (R-12). No designated or numbered object matches at any checked epoch, 2016–2026 (JPL sb_ident and SkyBoT, today's databases; the CFHT 2004 sb_ident query timed out). | `studies/2026-12-11-p1574-identity-precheck/REPORT.md` |
| **P1-574 2019 tracklet H200024** (2026-12-11) | **Pixels confirm a moving source.** The 2019-11-01 images are HSC-SSP PDR3 g-band data. P1-574 is detected at the expected position in all six 150 s visits (S/N 4.2–6.1, centroid ≤ 0.28″, g ≈ 25.0–25.4), including visit 190194, which the tracklet does not include. 2019-10-02 HSCLA r images show no static source there. Chance coincidence with an unrelated tracklet of that night: P ≈ 3 × 10⁻⁴ **[STAT]**. Interpretation **[HYP, strongly supported]**: H200024 is P1-574, giving an independent 2019 epoch. The submitter is still unknown (Q-12). | `studies/2026-12-11-p1574-h200024/REPORT.md` |
| **P1-574 refit with 2019** (2026-12-11) | **2019 consistent with the 2016–2023 orbit.** The archived fit reproduces exactly. Adding the five H200024 positions: largest residual 1.2σ, Δχ² = 3.4 for 10 data. Elements move by ≤ 0.56σ: a = 43.0799 ± 0.0046 AU, e = 0.03775 ± 0.00006, i = 0.5064° **[CALC]**. The adopted orbit in the documents is unchanged until the owner decides (R-11). | `studies/2026-12-11-p1574-refit-2019/REPORT.md` |
| **P1-574 Rubin cross-check** (2026-12-11) | **No public Rubin record of P1-574** (Amendment 3 verdict; the frozen and Amendment 2 Fink controls failed, so those verdicts are "Incomplete"). The DP1 and DP2 fields lie 22° or more from the path. Seven July 2025 LSSTCam visits contained the position, but all were too shallow (best r 5σ depth 23.8 vs r ≈ 24.3). There are no X05 ITF tracklets within 1°. The one SkyBoT formal match, 2025 MA127, is a main-belt asteroid. **Post hoc:** Fink has no LSST alerts at all in P1-574's region yet, so the alert check has no power. **[HYP]** P1-574 is at Rubin's single-visit limit (28 % of 2026 r visits reach it), so an independent Rubin detection within the coming seasons is possible and over the survey likely. | `studies/2026-12-11-p1574-rubin-check/REPORT.md` |
| Phase 0 candidates (#1–#22) | Superseded: Phase 1 found all 23 tracks again independently (≤ 0.12″) under P1 names, and 2 of the 18 candidates were then rejected by rule 2 (bright star). Phase 0 statuses stay in `EXT_REPORT.md` | `RESULTS.md §1–2` |
| Research brief for professionals (2026-12-11) | **Sent to M. Pöntinen on the evening of 2026-12-11; no reply yet.** The sent brief and supplement are frozen. A later addendum (`brief/supplement_addendum/`) holds a draft ADES file and pointers to the 2019 results. A 4-page English brief with figures and a supplementary data package (astrometry, orbit solutions, observation index, list of missing items). It reports no new analysis. It also states that the exploratory DECam 2023 position is in every orbit fit. | `brief/README.md` |
| MPC submission | **None made.** Owner direction (2026-12-11): submit nothing for now, and ask the experts contacted with the brief how to report, given the 2019 tracklet (Q-01, R-12) | `OPEN_ISSUES.md` Q-01, R-12 |

## Claims that must not be made

- That any candidate, including P1-574, is "confirmed", "discovered" or "a new TNO" as established fact.
- That NISP detections confirm individual candidates or show motion (W-02, W-03, N-05).
- That DECam "rediscovered" a candidate without the qualifier "doubtful, method gate failed" (E-07).
- That P1-574 has a "reliable 19.3-year arc" or orbital elements at the 10⁻⁵ level. By owner decision (R-02, O-09) the project claims only the 2016–2023 arc.
- That a peak S/N corresponds to a global false-alarm probability (blank distributions are heavy-tailed).
