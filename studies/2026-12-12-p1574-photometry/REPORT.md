# P1-574: DES photometry on a common calibration (R-03) — report

- **Study ID:** 2026-12-12-p1574-photometry
- **Plan:** [`PLAN.md`](PLAN.md) (Step 0 diagnosis and plan at `fdbc326`). Amendment 1 and
  [`config/config.json`](config/config.json) were frozen at `1163c88`, before any fixed-position target
  flux was computed. Amendment 2 is post hoc and was written after the fluxes were seen.
- **Run:** 2026-12-12 (UTC). Inputs are listed in [`results/MANIFEST.json`](results/MANIFEST.json)
  (sources, product IDs, SHA-256).

**Question and main finding.** Why do the DES 2016–2018 magnitudes of P1-574 disagree? Codex measured
r ≈ 23.4–23.8, the review r ≈ 24.7–25.0, and other epochs r ≈ 24.2–24.4.

- The disagreement between Codex and the review is an **implementation error in the review code**.
  `review574/code/r3_des.py` applies the colour terms with the wrong sign. Correcting only that line
  makes the review agree with Codex.
- Independent forced photometry at fixed, DES-free positions, calibrated to Legacy Surveys DR10, gives
  a combined DES reduced magnitude of **H_r = 7.49 ± 0.09** (S/N 12.7). DECam 2023, measured the same
  way, gives **7.62 ± 0.14**.
- The frozen rule gives z = −0.60, so **R-03 is resolved**. The main remaining uncertainty is a
  **2.8σ tension** between DES and the archived Subaru 2020 r2 magnitude (H_r 8.01 ± 0.07).

**Type of work.** Mostly a reproduction and a technical correction, plus one test whose rule was frozen
before its data were seen. It is not a blind confirmatory test: the Step 1 reproduction had already
exposed the season-peak amplitudes (Amendment 1).

## Data and method

1. **Reproduction (Step 1).** Copies of the archived scripts were run in `$WORK` on NOIRLab pixels
   fetched again for this study:
   - the review's `review574/code/r3_des.py` (scan, `R3RULE=A1`, 200 blank shifts);
   - Codex's `subaru/des/code/scan.py`, with the stored `jobs.json` and `reference.npy`.

   The colour-sign test changed one line in a separate copy:
   `col = {"r": 0, "i": -0.25, "g": 0.6}` became `{"r": 0, "i": +0.25, "g": -0.6}`. This matches
   R3_PROTOCOL §4 (r−i = 0.25, g−r = 0.6) and `subaru/validation/code/imaging.py`. Output:
   [`results/reproduction.json`](results/reproduction.json); the archive diagnosis is in
   [`results/archive_diagnosis.json`](results/archive_diagnosis.json).
2. **Positions** ([`code/positions.py`](code/positions.py), [`results/positions_des.json`](results/positions_des.json)).
   The archived `validation/code/refit.py` was run from a copy. The fit uses the following positions:
   - Subaru 2020-10-14, the accepted held-out night;
   - H200024 (HSC-SSP 2019, 5 positions);
   - CFHT 2017 (2 positions, supported by both analyses; Amendment 1).

   The fit includes no DES data: χ² 20.66/40, a = 43.0825 ± 0.0062 au. It predicts the 18 DES
   exposures with σ_major 0.06–0.23″, within 0.29″ of the adopted orbit. Without CFHT 2017,
   σ_major would be 4–6″.
3. **Forced photometry** ([`code/forced.py`](code/forced.py)). The same code measured DES and the
   reference epochs, on single DECam instcal CCDs.
   - **Astrometry:** WCS shifted to Gaia DR3.
   - **Target flux:** ePSF from 17.5–21 mag Legacy Surveys stars. The fitted amplitude and constant
     at the predicted position give the flux. Legacy Surveys neighbours within 6″ are subtracted first.
   - **Calibration:** the zero point comes from the same PSF fit to 17.5–21.5 mag Legacy Surveys
     stars, so no separate aperture correction is needed.
   - **Noise:** the empirical σ comes from about 400 blank positions.
   - **Position-error flux loss:** a ratio from 150 injections at offsets drawn from the position
     covariance.
   - **Validation:** in development on 2013 CCDs with no target present, star fluxes agreed with the
     catalogue at 1.00 ± 0.03.
4. **Reference epochs** ([`code/fetch_decam.py`](code/fetch_decam.py), [`results/positions_ref.json`](results/positions_ref.json),
   [`results/forced_ref.json`](results/forced_ref.json)). DECam 2023-12-30/31 (4 g, 4 r, 4 i) and
   DECam 2024-10 to 2025-01 (12 g, 11 r, 10 i; 50 s each), projected from the same orbit.
5. **Combination** ([`code/combine.py`](code/combine.py), [`results/combined.json`](results/combined.json)).
   - **Geometry:** two-body, H = m − 5 log(rΔ) − βα with β = 0.14 ± 0.05.
   - **Fit:** a least-squares fit in flux of H_r per epoch group, with prior colours g−r = 0.9 ± 0.1
     and r−i = 0.30 ± 0.10, or with fitted colours.
   - **Assessment** ([`code/assess.py`](code/assess.py), [`results/assessment.json`](results/assessment.json)):
     z = ΔH / √(σ_DES² + σ_ref² + 0.15²). The primary reference, fixed in the config, is DECam 2023
     measured with `forced.py`.
6. **Post hoc (Amendment 2):**
   - exposure quality cuts ([`code/qc.py`](code/qc.py));
   - per-band, colour-free magnitudes ([`code/perband.py`](code/perband.py));
   - secondary references;
   - static-source checks ([`code/static_ls.py`](code/static_ls.py), [`code/static_check.py`](code/static_check.py));
   - a run without the flux-loss correction.

Commands: each script's docstring gives its usage. All of them take `--work` and `--out` (or `--config`).
Large files stay in `$WORK=/tmp/euclid-ees-tno-work` and are identified by checksum in the manifest.

## Results and evidence

### 1. The Codex–review disagreement is a sign error in the review code

- **[CALC]** Both archived pipelines reproduce exactly from the re-fetched pixels.
  - Review A1 season peaks: 2016 s = −0.077 (S/N 9.47); 2017 s = −2.233 (S/N 30.5); 2018 s = 2.166 (S/N 6.11).
  - Codex: 2016 S/N 7.70 (r-equivalent 23.90); 2018 S/N 8.59 (23.73).
  - The review's "r ≈ 24.7–25.0" is its amplitude at s = 2.165, converted to total magnitudes:
    25.01, 24.86 and 24.74.
- **[CALC]** In `r3_des.py` line 336 the colour offsets have the opposite sign to R3_PROTOCOL §4. The
  g and i images are therefore scaled the wrong way before they are combined with r. With only that
  line corrected:

  | Season | Review as archived (s = 2.165) | Review, sign corrected | Codex (archived and reproduced) |
  |---|---|---|---|
  | 2016 | S/N 6.03, r 25.01 | S/N 8.95, **r 23.92** (now the season peak) | S/N 7.70, r 23.90 |
  | 2017 | S/N 6.81, r 24.86 | S/N 8.55, **r 24.20** | — (not used by Codex) |
  | 2018 | S/N 6.11, r 24.74 | S/N 10.0, **r 23.83** (season peak) | S/N 8.59, r 23.73 |

  The review's A2 statistic (minimum S/N over the three seasons at a common s) rises from 6.03 to 8.58.
- **[STAT]** The review's A1 rule, applied to the corrected output:
  - the 2016 and 2018 peaks now agree in s (P2 consistent);
  - 0 of 200 blank shift pairs coincide.

  As archived, the result was "not supported" (P2 inconsistent; blank coincidence 0.01). With the
  correction, the protocol table gives **"weak support"**. Both peaks remain below the blank 95%
  quantiles (211 and 28), a combination the protocol table does not list explicitly. This is a
  correction applied after the archived outcome was known. It is not a new blind test.
- **[OBS]** Comparing DES apparent magnitudes directly with those of other epochs also misleads.
  The geometric term 5 log(rΔ) + 0.14α is 16.34 in 2016 but 16.54 on 2023-12-31, where α = 1.30°.
  At equal H, DES should therefore look about 0.2 mag brighter.

### 2. Fixed-position forced photometry (frozen rule)

Per DES exposure: flux corrected for the position-error loss (nmgy; 22.5 − 2.5 log₁₀ gives AB mag).

| Exposure | Band | Flux | S/N | mag | Extended LS neighbour |
|---|---|---|---|---|---|
| c4d_160910_075017 | r | 0.398 ± 0.083 | 4.8 | 23.50 | |
| c4d_160910_075216 | i | 0.706 ± 0.113 | 6.3 | 22.88 | |
| c4d_160922_025848 | g | 0.094 ± 0.080 | 1.2 | 25.07 | |
| c4d_161118_023626 | i | 0.325 ± 0.137 | 2.4 | 23.72 | |
| c4d_161118_023827 | r | 0.303 ± 0.078 | 3.9 | 23.80 | |
| c4d_161124_015757 | g | 0.337 ± 0.233 | 1.4 | 23.68 | 24.5 mag at 2.3″ |
| c4d_161205_020939 | r | — | — | — | chip gap (S17/S11) |
| c4d_170822_073446 | i | 0.485 ± 0.121 | 4.0 | 23.29 | |
| c4d_170828_062628 | r | 0.300 ± 0.077 | 3.9 | 23.81 | |
| c4d_170828_062826 | g | 0.123 ± 0.061 | 2.0 | 24.77 | |
| c4d_171012_023619 | g | — | — | — | masked pixels |
| c4d_171022_040449 | r | 0.130 ± 0.081 | 1.6 | 24.71 | |
| c4d_171022_040649 | i | 0.241 ± 0.091 | 2.6 | 24.04 | |
| c4d_171022_040849 | g | 0.038 ± 0.061 | 0.6 | 26.04 | |
| c4d_180909_075025 | i | 0.297 ± 0.074 | 4.0 | 23.82 | 23.8 mag at 0.4″ |
| c4d_181018_043536 | i | 0.547 ± 0.125 | 4.4 | 23.16 | |
| c4d_181107_030711 | r | 0.254 ± 0.070 | 3.6 | 23.99 | |
| c4d_181108_031708 | g | 0.128 ± 0.063 | 2.0 | 24.73 | |

Per-exposure checks (`results/forced_des.json`):
- On every DES exposure the median photometry of 21–23 mag Legacy Surveys stars agrees with the
  catalogue within 0.07 mag (14–46 stars per exposure).
- In r and i, the fitted zero points agree with the DES header MAGZERO within 0.06 mag.
- In g they are 0.15–0.24 mag higher, and 0.56 mag higher for 161124 g. **[HYP]** This is probably a
  colour term between DES g and the DR10 (DECam) g used here, or a different header convention. The
  star check passes on these exposures; the g band carries little weight (S/N ≤ 2 per exposure).

Reduced magnitudes (prior colours, QC applied, all exposures):

| Group | H_r | S/N | n |
|---|---|---|---|
| **DES 2016–2018** | **7.49 ± 0.09** | 12.7 | 16 |
| DES 2016 | 7.18 ± 0.12 | 9.0 | 6 |
| DES 2017 | 7.73 ± 0.18 | 6.2 | 6 |
| DES 2018 | 7.54 ± 0.15 | 7.0 | 4 |
| **DECam 2023-12-30/31** | **7.62 ± 0.14** | 7.5 | 12 |
| DECam 2024-10 to 2025-01 | 7.83 ± 0.20 | 5.5 | 28 |

- **[STAT]** The joint fit has χ² 57.8 for 53 degrees of freedom. With the colours fitted:
  g−r = 1.14 ± 0.32, r−i = 0.40 ± 0.14, DES 7.52 ± 0.12, DECam 2023 7.65 ± 0.16.
- **[STAT] Frozen verdict.** Against DECam 2023: ΔH = −0.14, **z = −0.60**. Excluding the two
  exposures with an extended neighbour gives z = −0.78. The DES flux is detected at S/N 12.7, far from
  "consistent with zero". By the frozen rule, **R-03 is resolved**: under a common calibration, DES
  agrees with DECam 2023.
- **[CALC] Colours from the per-band, colour-free fit** (`results/perband.json`):
  - DES: r 7.51 ± 0.14, i 7.13 ± 0.12, g 8.63 ± 0.35;
  - DECam 2023: r 7.80 ± 0.24, i 7.13 ± 0.18;
  - DECam 2024: r 7.70 ± 0.25.

  The i band agrees exactly between DES and 2023. The r band differs by 0.29 ± 0.28.

### 3. Secondary references and remaining tension (post hoc)

The table compares each reference with the combined DES value, H_r = 7.49 ± 0.09.

| Reference | H_r | ΔH (DES − ref) | z |
|---|---|---|---|
| DECam 2023, forced.py (primary) | 7.62 ± 0.14 | −0.14 | −0.60 |
| DECam 2024, forced.py | 7.83 ± 0.20 | −0.34 | −1.31 |
| HSC-SSP 2019-11-01 g → r (1″ aperture, −0.12 ± 0.06 aperture correction, fitted g−r) | 7.54 ± 0.34 | −0.05 | −0.13 |
| Euclid VIS 24.21 → r (+0.28 ± 0.20) | 7.95 ± 0.21 | −0.47 | −1.73 |
| **Subaru 2020-10-14 r2 (archived Codex photometry, 24.34)** | **8.01 ± 0.07** | **−0.52** | **−2.82** |

- **[STAT]** The archived Subaru 2020 r2 magnitude is 0.52 mag fainter than DES (z = −2.8; −3.0 when
  the flagged exposures are excluded). Under the config's categories this is an unresolved tension.
  It applies to a secondary reference, so it does not change the frozen verdict.
- **[CALC]** The Subaru value agrees with the DECam 2023 r band (7.80 ± 0.24) and with Euclid VIS
  (7.95 ± 0.21). The archived DECam 2023 pilot value, r 24.36, corresponds to H_r ≈ 7.82. **[HYP]**
  Taken together, the epochs scatter at a level that could come from a rotational light curve, from
  a slightly brighter 2016 season, or from the colour assumed for each band conversion. The data do
  not distinguish these explanations.
- **[STAT]** 2016 is 0.55 ± 0.22 mag brighter than 2017 (2.5σ). One test among three season pairs.
  DES 2017–2018 without 2016 would be about 7.6, consistent with Subaru at about 2σ.

### 4. Sensitivity and controls

- **Colour prior.** Over g−r 0.8–1.0 and r−i 0.2–0.4, ΔH(DES − 2023) ranges from −0.12 to −0.15
  (`prior_colour_shifts`).
- **Phase coefficient.** With β = 0.09, DES is 7.56 and 2023 is 7.72. With β = 0.19, DES is 7.49 and
  2023 is 7.59. Both stay within |z| < 1.
- **No flux-loss correction** (`results/combined_noinj.json`, `results/assessment_noinj.json`).
  DES becomes 7.54 ± 0.09 and 2023 becomes 7.63 ± 0.14 (z = −0.37). The correction (DES ratios
  0.88–0.99) may be overestimated, because σ_major is a conservative bound. It does not drive the result.
- **Quality cuts (post hoc).** These cuts remove 5 of 61 exposures, all from 2024: two near a
  14–14.6 mag star at 3.8″, and three under cloud. Without the cuts the joint χ² is 886, dominated by
  the residual of the bright star (`results/combined_noqc.json`). The cuts remove no DES or 2023
  exposure, so the frozen comparison is unaffected.
- **Static sources.** **[OBS]** A static source under the DES positions would brighten DES. Legacy
  Surveys DR10 residual images at the DES positions (`results/static_ls.json`) give S/N 1.8, −1.1, 1.2,
  1.2, 2.1, 0.8, 3.3 (171022 r), 0.9, 1.1 and −0.1.
  - None reaches 5σ, and the 3.3σ case (171022 r) is the faintest DES r exposure.
  - The small positive mean is partly expected, because P1-574 itself contributes to the DR10 coadds
    at a different position each night.
  - The residual-image calibration is unreliable (3–9 stars, flux ratios 0.7–2.1). Only the S/N is
    used. This is a weak check.
  - `results/static_check.json` (downloaded CCDs at other epochs) has almost no coverage of the DES
    positions and is uninformative.
- **Eddington bias (Step 0 hypothesis).** **[CALC]** Not borne out. At fixed positions the DES fluxes
  are as bright as, or brighter than, Codex's peak-selected values. For example, 160910 r gives
  0.347 nmgy before the flux-loss correction. Step 0's suggestion of a 0.4–0.6 mag selection bias is
  withdrawn (Amendment 2).

## Limitations and implications

- **Prior access.** When the config was frozen, the season-peak amplitudes from Step 1 had already
  been seen. No fixed-position flux had been computed. The quality cuts, the secondary references and
  the static checks are post hoc.
- **Shared observations.** The DES result comes from the same exposures that Codex and the review used.
  It checks the implementations and the calibration, not whether the object exists.
- **The verdict depends on DECam 2023 as the primary reference.** That epoch has S/N 7.5. The archived
  Subaru 2020 r2 value remains in 2.8σ tension with DES. An independent measurement of the Subaru 2020
  frames on a common calibration would test whether that tension is real. It needs the HSC pixels (`hscla-cache`).
- **Colour and band conversions.** The HSC g value depends on the fitted g−r and on an assumed
  aperture correction. The VIS conversion uses an assumed VIS − r. The fitted g−r of 1.14 ± 0.32 is
  red but poorly constrained.
- **What this changes.**
  - R-03 can be marked resolved for the Codex–review disagreement and for DES against DECam 2023.
  - The review's DES A1 grade becomes "weak support" once its sign error is corrected (affects R-06).
  - The adopted orbit, the arc decision (R-02/R-11) and the discovery claim are unchanged. No DES
    position was refitted.
  - The archived review files are left unchanged; this report is the linked correction.
