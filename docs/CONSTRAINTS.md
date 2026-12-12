# Decisions and constraints register

Use the [work guide](../AGENTS.md) to choose the level of preparation and
[study instructions](../studies/README.md) for the research record. Section G
applies to new work from 12 December 2026. Instrument and method entries apply
within their stated domains. A rule for a particular dataset, test or catalogue
does not automatically extend to unrelated work.

For a historical result, the original report, registered protocol and amendments
govern interpretation. Consult the Chinese source in `archive/euclid-ees/` where
a summary differs. The [previous register](https://github.com/Atlantis138/euclid-ees-tno/blob/pre-agent-guidance-20261212/docs/CONSTRAINTS.md)
preserves the earlier wording. Existing commitments and verdicts stand.

## Maintaining the register

Keep a stable ID for each decision. When a method changes, record its scope,
reason, evidence, effective date and successor. Mark a completed study-specific
rule CLOSED and a replaced rule SUPERSEDED. Preserve its source and the meaning
of earlier results. A one-off debugging choice belongs in the study record.
Changes to adopted project results or release permissions require explicit approval.

**Status vocabulary**

- **ACTIVE**: applies within the stated scope. Document and justify a proposed alternative before using it for a new formal test.
- **ACTIVE-DEFAULT**: use the original setting for reproduction. Record alternatives as separate comparisons.
- **CLOSED**: applied only within one finished phase. Keep it for interpreting that phase's results. It does not bind new work.
- **SUPERSEDED**: replaced. The entry names what replaced it.
- **WITHDRAWN**: a claim or rule that was retracted. The retraction stays visible.
- **PENDING**: a proposal. It may be explored within an authorised task. Adoption is a separate decision.

**Source abbreviations** (all under `archive/euclid-ees/`)

| Code | File | Numbering in source |
|---|---|---|
| P0 | `PHASE0_PLAN.md`, `PHASE0_REPORT.md` | sections § |
| D*n* | `DECISIONS.md` | D1–D17 (main line: phase 0, 1, 2) |
| X-D*n* | `DECISIONS_EXT.md` | D7–D12. **Separate series**: these clash with D7–D12 above and are unrelated to them. |
| PX | `PLAN_EXT.md`, `EXT_REPORT.md` | sections A–D |
| P1 | `PHASE1_PLAN.md`, `PHASE1_REPORT.md` | § |
| P2 | `PHASE2_PLAN.md`, `PHASE2_REPORT.md` | A1–A6, B, C |
| SUB | `subaru/SEARCH_PROTOCOL.md`, `subaru/REPORT.md` | Codex, Subaru 2020 search |
| VAL | `subaru/validation/PROTOCOL.md`, `…/REPORT.md` | Codex, frozen `a71e53f` |
| DES | `subaru/des/PROTOCOL.md`, `…/REPORT.md` | Codex, frozen `db917a1` |
| R3 | `review574/R3_PROTOCOL.md`, `…/ZERO_TRUST_REVIEW.md` | zero-trust review: frozen `583cebb`, amendments A1, A2, R3-Subaru, H-A2 |

New IDs: `G-` (governance), `T-` (time/geometry conventions), `S-` (survey search), `K-`
(known-object handling), `N-` (NISP), `E-` (external imaging: DECam/HSC/CFHT), `O-` (orbit /
P1-574 follow-up), `W-` (withdrawn claims and corrections).

---

<a id="g-research-governance-all-active"></a>

## G. Research practice and permissions

| ID | Current practice | Historical basis |
|---|---|---|
| G-01 | **Pre-register confirmatory tests.** Commit the protocol and configuration before fetching or inspecting evaluation data. State prior exposure, controls and criteria. Exploration, debugging and reproduction need a proportionate record and no advance protocol. | P0 §5.1; every plan |
| G-02 | **Log every change.** Any change made after pre-registration is logged with its time, what had already been seen, and why it was made. The result under the original rule is still reported. | P0 §5.1; D-series; R3 A1/A2 |
| G-03 | **Assess post-hoc evidence separately.** Identify data-dependent choices, trials and selection effects. Consider sensitivity and independence. Keep the registered outcome visible. The one-grade limit remains binding for R3-A2 and H-A2 and any protocol specifying it. New studies have no automatic grade adjustment. | R3 A2, H-A2; D16; X-D12 |
| G-04 | **Blind survey selection.** Commit the candidate list before inspecting unidentified candidate images for a blind evaluation. Document prior inspection when developing methods on familiar images. | P1 §6; D11 |
| G-05 | **Validate automated vetting.** Apply cuts to known real objects before candidate classification. Investigate unexpected rejection rates and document failures before relying on the classifier. | P1 report §5.1 (lesson of D11/D12) |
| G-06 | **Trace every loss.** Every lost known object and every lost injected source needs a stated cause. "Unknown" is a valid answer only after you have investigated. | P0 §5.3 |
| G-07 | **A deep image is not a stationarity test.** "Something is in the deep image there" is not evidence that a source is stationary. A TNO appears in deep stacks of its own field. | P0 §5.2 |
| G-08 | **Explain the origin of results.** Distinguish measurements, model outputs and estimates in prose, table headings or captions. Report limitations, failed controls and null results. Never fill a failed step with simulated data. | P0 §5.17 |
| G-09 | **External actions.** Obtain explicit approval for MPC submissions, correspondence and publication of new results. Keep private communications out of public records. | every plan and report |
| G-10 | **Evaluate each claim separately.** Assess source reality, linkage, orbit quality and catalogue identity from evidence. Cite MPC records for official status. Changing project designations or adopted claims requires approval. Use [OBS], [CALC], [STAT] and [HYP] for key findings in formal reports. Clear prose suffices elsewhere. | all reports; owner instruction 2026-12-11 |
| G-11 | **Keep large data out of git.** Large intermediate files are deleted after processing, or kept in external caches with checksums (`docs/DATA.md`). Only small derived products go in git. | P0 §5.12 |
| G-12 | **Credentials come from the environment** (e.g. `HSCLA_USERNAME`, `HSCLA_PASSWORD`) and are never committed. | SUB REPRODUCE |
| G-13 | **Preserve original records.** Keep the archive read-only. Place new research in `studies/<id>/` and link corrections to their sources. Use a registered protocol for confirmatory tests. | this migration |

## T. Time, geometry and astrometric conventions

| ID | Rule | Status | Source |
|---|---|---|---|
| T-01 | Observer for Euclid is JPL Horizons `500@-680`. Geocentric predictions are off by about 58″. | ACTIVE | P0 §1, report §5.1 |
| T-02 | Euclid VIS exposure mid-time = TAP start + EXPTIME/2 **+ 9.3 s**. Calibrated on main-belt asteroid trails (long exposures 8.8–10.0 s, short 9.31 ± 0.21 s). A stack's epoch is the exposure-time-weighted mean of its frame mid-times. | ACTIVE | D3; `data/timing.json` |
| T-03 | Compute the Sun direction for the acceleration term from geocentric (GCRS) coordinates, not barycentric ICRS: 84.5° vs a spurious 6°. | ACTIVE | P0 report §5.7 |
| T-04 | Track model: linear motion plus an observer-acceleration term along the anti-solar sky direction, magnitude k = C/Δ, with C ≈ 0.1066 ″h⁻²AU at elongation ≈ 85°. Accept only if k ≥ −3σ. | ACTIVE | D5 |
| T-05 | Stack-position error model: σ₁ = √((120 mas/SNR)² + (4.8 mas)²) per coordinate. For moving objects, add **13 mas** in quadrature. | ACTIVE-DEFAULT | D4, D5 |
| T-06 | Single-exposure (DET) error per exposure and coordinate: σ = √((A1/snr)² + B1²) with **A1 = 187 mas, B1 = 8.0 mas** (Phase 1, calibrated on about 10⁵ reference sources). Phase 0 values A1 = 193, B1 = 7.2 mas are superseded. Short 89.5 s exposures are used only when stack S/N > 40. | ACTIVE-DEFAULT | D8 → P1 report §3.5 |
| T-07 | DET FLG bits: 0+4 cosmic ray, 1 hot pixel, 18 and 23 defects, **24 = object mask (not bad)**. Bad = any bit except 24. Drop an exposure if any bad pixel lies within 5×5 px of the target. | ACTIVE | D8 |
| T-08 | The archive PSF file is a 9×9 grid, not a single PSF. Use the central stamp and measured aperture corrections. | ACTIVE | D4; P0 report §5.3 |
| T-09 | Subaru HSC `DATE-AVG` is a TAI mid-point. Convert it to UTC. | ACTIVE | SUB report |
| T-10 | DECam mid-time = `DATE-OBS` (UTC) + EXPTIME/2, with no extra offset. | ACTIVE | PX B2 |
| T-11 | For a long-arc orbit: ICRF topocentric directions with an iterated light-time correction; DE440s planetary ephemeris; Sun plus four giant planets integrated. The DE440s checksum is recorded in SUB REPRODUCE. | ACTIVE-DEFAULT | SUB, VAL, DES, R2 |

## S. Survey search (Phase 0 → Phase 1)

| ID | Rule | Status | Source |
|---|---|---|---|
| S-01 | Detection inputs: S/N ≥ 5, SEP flag ≤ 1, weight wrel > 0.5, point-like fr < 1.45 px. | ACTIVE-DEFAULT | P1 §4 |
| S-02 | **Static rule A**: a source counts as stationary if, in another stack at least 1 h apart that covers the position, any source lies within r = max(5√2·σ₁, 0.05″). Rule B, which scales the radius with Δt, was tested and **not adopted**: +7.1 points at 0.02–0.05″/h, below the pre-set +10-point threshold. | ACTIVE-DEFAULT | P1 §4.1; D7 |
| S-03 | Tier-1 link: 0.02–**1**″/h, magnitude consistency within 0.5 mag + 3σ, ≥ 3 detections, acceleration model with χ² p ≥ 10⁻³ and k ≥ −3σ; keep the longest track. | ACTIVE-DEFAULT | P1 §4 |
| S-04 | Upper rate limit lowered from 10″/h to **1″/h** after the first run produced two physically impossible 6″/h point-source tracks. Post hoc; removed 2 tracks. Faster objects need trail detection, which is not implemented. | ACTIVE (post-hoc in origin) | D6 |
| S-05 | Tier 2 (slow, 0.005–0.3″/h, ≥ 6σ) runs and is reported, but **is not used for conclusions**. It produced 5 null-test tracks, and all 15 of its real tracks were static residuals. | ACTIVE | P1 report §3.2 |
| S-06 | Null test: classify stationarity at the true positions **first**, then shift stack k by k×S (S = 150/300/450/600″). Two earlier wrong implementations were discarded. | ACTIVE | D4; P0 report §5.8 |
| S-07 | Fake objects carry physical curvature (Δ 20–100 AU) and moving-object errors. The efficiency must include the wrel > 0.5 cut: factor 0.963, looked up from the nearest real source within 10″. | ACTIVE | D6, D13 |
| S-08 | Density area must use the same criterion as fake placement: ≥ 3 full-depth stacks, **16.01 deg²**, not the 17.25 deg² coverage grid. Count only tracks whose first detection lies inside this area. | ACTIVE | D13 |
| S-09 | Tile search: detection index `i` refers to the RA-window sub-table. Convert it with `18_collect.global_rows` before any lookup. | ACTIVE (code invariant) | D11 |
| S-10 | Vetting rule 1 (static residual): test the first-epoch position at every epoch where the **fitted model** predicts the object has moved ≥ 0.4″, not where the detections themselves moved. | ACTIVE | D11 |
| S-11 | Vetting rule 2: within 20″ of a VIS < 17 star, or on a spike or ghost. Its completeness cost is 0.951 and enters the density. | ACTIVE | P1 §6; D12 |
| S-12 | Vetting rule 3 fires only when the stamp is truncated by the stack boundary, or when a zero-weight region within 2″ reaches the stamp edge and spans ≥ 40 px. The literal rule (any zero-weight pixel within 2″) is superseded but stored as `rule3_literal`; it would have removed 30 tracks. | ACTIVE | D12 |
| S-13 | Vetting rule 4: visual check for non-point-like morphology. | ACTIVE-DEFAULT | P1 §6 |
| S-14 | 5 observations (66217, 66219, 66234, 66329, 66333) have no DR1 VIS stack and are excluded from Phase 1. | CLOSED (data fact) | D9 |
| S-15 | Phase 0 sub-area selection: the D2 greedy rule and target definitions. | CLOSED | D1, D2 |
| S-16 | Phase 0 pass criteria (astrometry ≤ 30 mas, recovery ≥ 70 %, false ≤ 20 deg⁻², ≤ 20 min/obs). All met. | CLOSED | P0 §4 |
| S-17 | Phase 1 sanity checks: null ≤ 1 deg⁻², recovery ≥ 70 %, ≤ 20 min/obs, single-exposure validation p ≥ 0.01. All met. | CLOSED | P1 §8 |
| S-18 | Proposed for any future rerun: adopt static rule B; pass fakes through the wrel and spike cuts; synthesise the 5 missing stacks from DET frames. | PENDING | P1 report §7.4 |

## K. Known-object handling

| ID | Rule | Status | Source |
|---|---|---|---|
| K-01 | A known object is a recovery **target** only if its Horizons 3σ uncertainty is ≤ 60″. | ACTIVE | D1 |
| K-02 | **Reliable identification** requires: unc3 ≤ 60″; separation ≤ max(1″, 1.2·unc3); rate difference ≤ 50 % + 0.05″/h; PA difference ≤ 30°. Otherwise the match is labelled "tentative" and the track is handled as unidentified. Supersedes the Phase 0 code, which used a 300″ cap and no motion check. | ACTIVE | D10 |
| K-03 | `known.json` `rate_arcsec_h` is **not** the rate at the observation epoch. Recompute the rate by differencing a Horizons position table at the detection time. | ACTIVE | D10; P0 report §5.6 |
| K-04 | A SkyBoT match also needs rate agreement. A position-only match once picked a 44″/h main-belt asteroid. | ACTIVE | P0 report §5.9 |
| K-05 | PX A2 criteria for "possibly known": inside the 3σ ellipse + 2″, Δrate < 0.05″/h, ΔPA < 20°. | CLOSED (Phase 0 candidates) | PX A2 |

## N. NISP near-infrared photometry

| ID | Rule | Status | Source |
|---|---|---|---|
| N-01 | Forced 0.45″ aperture photometry on Y/J/H single frames, at track positions interpolated to each frame's mid-time. | ACTIVE-DEFAULT | P0 S10; P1 §7 |
| N-02 | Old outlier rule: drop single values more than 1 mag from the median. It applied only when the median was already a detection, so blank-sky outliers passed. | SUPERSEDED by N-03 | D6; P1 §7 |
| N-03 | **Current rule:** within one observation and band with ≥ 3 frames, drop any frame that deviates from the median of the others by more than 5× the combined error. The cut is symmetric and blind to detection. Then combine across observations by inverse variance. "**NISP support**" = **≥ 2 bands with S/N ≥ 4**. | ACTIVE | P2 B (from D14 exploration) |
| N-04 | A magnitude bin's NISP support counts only if the blank-track pass rate in that bin is p_b < 5 %. Otherwise the bin is "no discriminating power". Bins: 23–24.5, 24.5–25, 25–25.5, 25.5–26, 26–26.5, 26.5–27. | ACTIVE-DEFAULT | P2 B; D17 |
| N-05 | NISP frames are taken within 0.63 h of the VIS stack epoch, so NISP **cannot** show that an object moves. It shows only that near-IR flux sits at the position. | ACTIVE (interpretive) | D14 |
| N-06 | NISP results are for the population (purity per bin). They do not score individual candidates. | ACTIVE | P2 B |

## E. External imaging (DECam, Subaru HSC, CFHT)

| ID | Rule | Status | Source |
|---|---|---|---|
| E-01 | Parallax-line method: fit uniform 3-D linear motion to the Euclid positions for a trial Δ, then predict the position from the ground station. The locus over Δ is the "parallax line"; a source on it gives Δ. Euclid sits about 1.5×10⁶ km from Earth, so the offset is about 54″·(42/Δ). | ACTIVE | PX B4; `pipeline/ext_common.py` |
| E-02 | Static-source veto must use **Euclid VIS itself** (2–3 mag deeper), not only Legacy Survey DR10. | ACTIVE (lesson) | D15; P1 report §3.9 |
| E-03 | PLAN_EXT gate: at least 3 of 4 known TNOs recovered with \|ΔΔ\| ≤ 2σ. **Failed (2/4)**, so no "DECam confirmation" may be claimed for Phase 0 candidates. | CLOSED (outcome binding) | PX B5 |
| E-04 | X-D7: Julian-date error fixed before any data. X-D8: zero point via Gaia XP SDSS + DES transforms. X-D9, X-D10: static veto and "recovered" definitions (r+i judged, common reference time). X-D11, X-D12: post-hoc references only. | CLOSED | DECISIONS_EXT |
| E-05 | D15 pilot rules (VIS static veto, per-pixel outlier rejection, \|r − VIS\| < 0.75, sub-pixel projection). Exploratory and tuned while looking at results. | SUPERSEDED by E-06 | D15 |
| E-06 | Phase 2 DECam method A3: window = Euclid-only distance ±3σ, VIS 1.2″ and LS 1.6″ static veto, \|r − VIS\| < 0.75, 200 blank windows. A4: rediscovery needs S/N ≥ 5, off-line ≤ 3σ + 0.1″, FAP < 1 %. | ACTIVE-DEFAULT | P2 A3–A4 |
| E-07 | **A6 method gate failed** (2 of 6 reachable known objects). All Phase 2 DECam candidate results are therefore capped at "**存疑 / doubtful**". No grade A exists. | ACTIVE (binding on Phase 2 results) | P2 A6; D16 |
| E-08 | D16 alternative static rule (`DECAM_RULE=D16`): sensitivity analysis only, not adopted, because the blank false-positive rate rose to 3–21 %. | CLOSED | D16 |
| E-09 | Proposed for the next gate: leave known objects blended with static sources out of the denominator, and convert VIS to the observing band (r − VIS ≈ +0.5 for red TNOs). | PENDING (must be pre-registered) | P2 report §4.1; D16 |
| E-10 | **P1-195 was declared an artefact by eye, post hoc** (CCD edge, bad column). D16 says to remove it from the list, but it is still one of the 565 graded tracks in `data/phase2.json` (grade C, DECam "假象"). | CONFLICT → `OPEN_ISSUES.md` R-05 | D16; `data/phase2.json` |

## O. P1-574 follow-up (orbit and precovery)

| ID | Rule | Status | Source |
|---|---|---|---|
| O-01 | Subaru 2020 search criteria (Codex): joint S/N ≥ 7, ≥ 2 nights each ≥ 4, sign consistency, static and time-split checks. **Not shown to be pre-frozen**: protocol and results share commit `e29e545`. | CLOSED; provenance caveat | SUB; R3 R0 |
| O-02 | Frozen validation windows: a 3.44σ 2-D ellipse (nominal 99.73 %) from the frozen covariance, plus a 0.25″ per-axis WCS floor. Credible detection needs joint S/N ≥ 7, ≥ 2 independent groups or nights each ≥ 3, consistent motion, no static counterpart, and consistent flux (r2 ≈ 24.2–24.36, ±1 mag). | ACTIVE-DEFAULT (for new epochs) | VAL `a71e53f` |
| O-03 | DES precovery criteria: joint S/N ≥ 6, ≥ 2 nights each ≥ 2.5, \|r − 24.36\| ≤ 1, a point-source shape, and static and split checks. | CLOSED (applied) | DES `db917a1` |
| O-04 | Review R3 (frozen `583cebb`): blind scan along the line of variations (LOV) with a template from another night. **Inconclusive** (no template at the claimed s). | CLOSED | R3 |
| O-05 | R3-A1 adds a Legacy Survey DR10 catalogue static veto. Made **after a disclosed smoke-test peek**. Formal verdict: **not supported**. | CLOSED | R3 A1 |
| O-06 | R3-A2 (post hoc): M = max_s min(S/N per season, 2016–2018). Capped at "weak support". | CLOSED (post hoc) | R3 A2 |
| O-07 | R3-Subaru: frozen H1 (global peak, blank p < 0.01) and H2 (≥ 3 nights S/N ≥ 3). Result: H1 failed (p = 0.11), H2 passed, so **weak support**. | CLOSED (result) | R3, `4c487ff` / `a5babd3` |
| O-08 | R3 H-A2 (post hoc): M_H = max over s_H of min(S/N per night). The first run was invalid: 19 of 200 blanks had shifts almost parallel to the LOV and still crossed the object. The rerun excludes blanks with a perpendicular offset < 3″ (cut set post hoc; 1–3″ gives the same result) and finds M = 20.9 against ≤ 1.8 for 181 clean blanks. Verdict capped at **"support (post hoc)"**. | CLOSED (post hoc) | R3; `aafc8a4`, `529a87d` |
| O-09 | Do not quote orbital-element precision from the 2004-inclusive fit as reliable until the 2004 detection is independently supported. The project quotes only the **2016–2023 arc** and [solution B](../orbits/p1574.json) including the five H200024 positions. The 2004–2023 fit stays on record as Codex's result. | ACTIVE (owner decision 2026-12-11, R-02 and 2026-12-12, R-11) | ZERO_TRUST_REVIEW; owner |

## W. Withdrawn claims and corrections (stay visible)

| ID | Original claim | Status | Correction | Source |
|---|---|---|---|---|
| W-01 | "A one-day arc cannot constrain distance." | WITHDRAWN | The observer's acceleration near quadrature gives 1/Δ curvature of about 0.15″ in 11 h at 42 AU. | P0 report §0; D5 |
| W-02 | "NISP detections are independent evidence that the Phase 0 candidates are real and moving." | WITHDRAWN | Blank tracks pass 31 % of the time (X D2). NISP cannot test motion (N-05). | PX D2; D14 |
| W-03 | "399 of 561 Phase 1 candidates are NISP-detected, so NISP confirms them." | WITHDRAWN | Blank tracks pass 26 %. N-03 replaces the old criterion. | D14 |
| W-04 | "2015 VS207 was lost because of ephemeris error." | CORRECTED | It lay 1.8″ from the prediction but on a long diffraction spike, so the catalogue missed it. | P1 report §0 |
| W-05 | `PLAN_EXT §0.1`: "most tracks require extrapolation" (Julian-date error). | CORRECTED before any data | 13 tracks interpolate. | X-D7 |
| W-06 | Phase 0 #12 and #15 "possibly ghosts". | Tested, not supported | Both ghost tests negative; the matching motion vectors are unexplained. | PX D3 |

## Log

| Date (UTC) | Entry |
|---|---|
| 2026-12-11 | Register created during the migration to `euclid-ees-tno`. No scientific rule was added, removed or changed. Statuses only classify the existing rules. |
| 2026-12-11 | Re-imported after `my-pages` `main` advanced to `529a87d` (final review commit, H-A2 recalculated). O-08 updated. |
| 2026-12-11 | Owner decision on R-02: the project claims only the 2016–2023 arc for P1-574. O-09 changed from PROPOSED to ACTIVE. No archived result was changed. |
| 2026-12-12 | Revised G-01, G-03–05, G-08–10 and G-13 at the project lead’s request. Separate exploration, technical verification, registered tests and release decisions. No prior protocol, study grade or adopted result changed. |
| 2026-12-12 | Owner adopted B (the F1 inputs) under O-09. A is the prior baseline. C and D remain comparisons. No CFHT epoch entered B. |
