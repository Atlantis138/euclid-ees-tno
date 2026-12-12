# Survey results and sensitivity

**565 candidates** survived visual inspection across 16.01 deg². The main survey (§3) measures surface density and curvature distances. The follow-up tests (§4) assess contamination and the limits of ground-based recovery. The pilot samples (§§1–2) overlap the survey and should not be added to these totals.

[Browse tracks](https://atlantis138.github.io/euclid-ees-tno/candidates.html) · [Catalogue JSON](../site/data/candidates.json) · [P1-574 observations and fits](P1-574.md) · [Methods](METHODS.md)

## 1. Phase 0: rehearsal on 10 observations (`PHASE0_REPORT.md`, `data/phase0.json`)

| Item | Result | Label |
|---|---|---|
| Sub-area | 10 stacks, 66306–66350, 54.8 h span; chosen before download (D1, D2) | — |
| Astrometry vs Gaia DR3 | 5.7–7.5 mas per coordinate; systematics ≤ 1.3 mas | measured |
| Depth (66306 injection) | 50 % completeness at VIS **26.51**; S/N 5 at 26.46–26.50 | measured |
| Timing | +9.3 s exposure mid-time offset (D3) | measured |
| Known-TNO recovery (V < 24) | 72.7 % (8/11 object×stack); 7 of 8 targets found | measured (marginal pass) |
| Tracks | **23**: 5 known, 18 candidates; 0.11–0.28″/h | measured |
| Null tests | 0 false tracks ≤ 1″/h in 4 shifts; 95 % upper limit 0.86 deg⁻² | statistical |
| Fake-object linking | 94.6 % (297/314); 72 % below 0.035″/h | statistical |
| Curvature distances | Valid for 4-epoch tracks only (2013 SE106: 44 (31–74) AU vs 42.4); biased low when selected on k > 3σ | computed |
| Processing | about 8 min per observation | measured |

**Failures and corrections:** two wrong null-test implementations, both discarded (D4).
The PSF-grid misreading produced an aperture correction of 91.6, since fixed (D4). The
"distance not measurable" claim was wrong (W-01). The NISP "independent evidence" claim was
later withdrawn (W-02). The 2015 VS207 loss was later explained (W-04). The single-exposure
confirmation step was planned but not done in Phase 0.

## 2. External verification of Phase 0 candidates (`EXT_REPORT.md`, `data/ext.json`)

| Test | Result |
|---|---|
| A. MPC/SBDB match (9 498 distant objects, 1 656 sent to Horizons) | 17 of 18 candidates have no match. #1 "possibly 2021 AN28" (a 7-day-arc lost object, so the match is very weak). ITF: 0 rows in the region |
| B. DECam recovery test (≥ 3 of 4 known TNOs) | **2/4 recovered.** RM279 fell in a chip gap; QT91 was blended and vetoed. The two recovered objects gave parallax distances within 1.1σ of Horizons (0.1–0.4 % precision) |
| C. Candidates | No "DECam confirmation" possible. 28 % of blank parallax lines give an S/N ≥ 4 peak. #19 is the best case (41.1 AU, S/N 5.6), but about 1 in 8 blank lines reach the same S/N, so it stays **doubtful** |
| D1. Null tests by magnitude | Gave no new information (0 false tracks in both bins) |
| D2. NISP blank control | **Pre-set criterion not met**: blank tracks pass 31 %; P(≥ 12/18) = 0.002 > 10⁻³ |
| D3. Ghost check of #12 and #15 | Both tests negative |

Final per-candidate statuses are in `EXT_REPORT.md` ("每个候选的最终状态"). None is confirmed.

## 3. Phase 1: full survey (`PHASE1_REPORT.md`, `data/phase1*.json`, `data/density.json`)

| Item | Result | Label |
|---|---|---|
| Observations processed | 144/149 (5 lack DR1 stacks, D9) | fact |
| Depth | m50 = **26.49 ± 0.03** (9 injected observations); S/N 5 median 26.49 | measured |
| Search area | **16.01 deg²** (≥ 3 full-depth stacks) | computed |
| Tracks | **633** (Tier 1: 618; Tier 2: 15); 21 known; 612 unidentified → **565 kept**, 47 rejected (rule 1: 18; rule 2: 29; rules 3 and 4: 0) | measured |
| Null tests | 6 false tracks in total (Tier 1: 1), 0.094 deg⁻²; expected chance tracks in the real search about 0.25 | statistical |
| Fake-object efficiency | 94.0 % overall; 97 % at 23–25 mag, 81 % at 26–26.5; 69 % at 0.02–0.035″/h | statistical |
| Known-object recovery | 93.9 % object×stack (target ≥ 70 %); 21 of 28 linked into tracks. Each of the 7 failures has a traced cause (coverage, spike, wrel) | measured |
| Single-exposure distances | Validation on 21 known TNOs: χ² 18.1/21, p = 0.64. 177 candidates fitted; **86 at ≥ 3σ**, 24–59 AU, median 40 AU, ±25 % | computed; the ≥ 3σ subset is biased low |
| NISP (original criterion) | 399/561 candidates; **withdrawn as evidence** (W-03) | — |
| MPC ITF (initial survey search) | 0 matches (3 741 rows, 1 079 tracklets) | measured |
| Surface density (efficiency-corrected) | N(<25) = **7.0 ± 0.7** deg⁻², N(<26) = **27.5 ± 1.4** deg⁻²; slope 0.66 mag⁻¹ (24–26); consistent with Fraser et al. 2008 after a VIS→R conversion (VIS ≈ R + 0.4 ± 0.2, an **estimate**) | statistical |
| Brightest new candidates | 6 with VIS < 24 (P1-404, P1-346, P1-284, P1-508, P1-426, P1-194) | measured |
| Low-confidence | P1-142, P1-150, P1-180 (0.025–0.029″/h; rule 1 cannot test them) | flagged |

**Failures and fixes:** D11 (tile-row index bug; first reveal deleted unseen, list re-frozen).
D12 (rule 3 removed real objects at random). D13 (efficiency overestimated by about 4 %). Known-object
linking was 83 % against about 97 % expected, P ≈ 6 %, which hints that the bright-end
efficiency is a few percent lower than measured. The density was **not** corrected for
diffraction spikes. Tier 2 is unusable at this data volume.

## 4. Phase 2: independent checks (`PHASE2_REPORT.md`, `data/phase2.json`)

| Test | Result |
|---|---|
| DECam targets | 419 (402 candidates, 17 known) |
| A6 recovery test (known objects brighter than the local 5σ limit) | **2/6 recovered** (2013 RQ156 and 2013 SE106 recovered). Post-hoc diagnosis: 2 blended with static sources, 1 over-vetoed by LS, 1 red and at the r-band limit. Every miss was in the conservative direction. 2015 RN280 was also recovered but was outside the denominator |
| DECam candidates | "Rediscovery" by A4 but capped at doubtful: **P1-574** (42.98 ± 0.06 AU) and **P1-583** (34.43 ± 0.05 AU, no Euclid-only constraint). Doubtful: P1-599 (41.1 AU, FAP 2 %). Artefact: P1-195 (post hoc, by eye). 386 too faint, 7 "should be visible but not seen", 5 not covered. Expected false rediscoveries about 0.1 |
| A5 two-night check | No power (12-30 twilight depth r ≈ 23.5) |
| NISP re-measurement | 1 186 blank tracks: 5.2 % pass. Valid bins: **24.5–25** (purity 0.98 ± 0.02) and **25.5–26** (1.02 ± 0.13). All other bins have no discriminating power. 20 of 21 known objects supported |
| Grades | **A: 0** (insufficient known-object recovery) · **B: 195** · **C: 370**. C means "no valid evidence from this round", **not** "more suspect" |

## 5. P1-574 archival follow-up and review

See `docs/P1-574.md`. In short: Codex claims a 19.3-year arc (2004–2023), a = 43.081 AU,
e = 0.0377, i = 0.506°. The completed independent review supports Subaru 2020 (formally weak /
post-hoc support, substantively strong), DES 2016–2018 (weak, post hoc) and CFHT 2017. It finds
2004 insufficient and 2003 not supported. It recommends 2016–2023 as the reliable arc. The [adopted solution B](../orbits/p1574.json) includes the five H200024 positions and gives a = 43.0799 ± 0.0046 AU, e = 0.037746 ± 0.000056, i = 0.50638°.

The later [targeted orbit search](../studies/2026-12-11-p1574-identity-precheck/REPORT.md) linked P1-574 to H200024 with strong support from [six Subaru exposures](../studies/2026-12-11-p1574-h200024/REPORT.md). The initial survey search above used a different prediction.

A [forced-photometry study](../studies/2026-12-12-p1574-photometry/REPORT.md) put DES and DECam 2023/2024 on one Legacy Surveys calibration at fixed DES-free positions: DES H_r = 7.49 ± 0.09 agrees with DECam 2023 (7.62 ± 0.14). The review's fainter DES estimate came from inverted colour signs in its code (R-03 resolved). A [Subaru 2020 re-measurement](../studies/2026-12-12-p1574-subaru-photometry/REPORT.md) on the same calibration gives H_r = 7.84 ± 0.02; the archived Subaru magnitude was too faint by a filter term and a Gaussian-model flux loss.

## 6. Negative results worth remembering

- DECam single nights at r+i 3σ ≈ 25.0 cannot test candidates fainter than about VIS 24.9. To be useful, parallax ranging needs data about 1 mag deeper (PX conclusion).
- NISP blank false positives have a floor of about 5 % that does not depend on magnitude, set by sky coverage of background sources. A stricter S/N threshold does not remove it; static-source subtraction would be needed (P2 §4.2).
- The EES has **no repeat visits more than 1 day apart**. EES data alone cannot determine an orbit (P0 report §7.3).
- The Legacy Survey static veto leaves heavy-tailed residuals in blank windows (PX C; review R3). The blank distributions are not Gaussian, so a peak S/N must not be converted into a global false-alarm probability.
