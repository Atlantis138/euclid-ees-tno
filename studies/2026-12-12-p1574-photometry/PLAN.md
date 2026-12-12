# P1-574 photometric consistency (R-03): archive diagnosis and plan

Status: **exploratory**. Step 0 below is complete and uses only archived results. No pixels
were read. Steps 1–4 are a plan and have not been run.

## Question

R-03 records that Codex's DES measurements give r ≈ 23.4–23.8, the review's estimate on
the same orbit gives r ≈ 24.7–25.0 (±0.3), and other epochs give r ≈ 24.2–24.4. Are these
measurements inconsistent, or do their methods explain the differences?

## Step 0. Archive diagnosis (done)

Run with `python3 code/archive_diagnosis.py --repo <repo> --out results/`. Output:
[`results/archive_diagnosis.json`](results/archive_diagnosis.json).

### 0.1 Review value: inverted colour terms in the code [OBS of code; CALC of impact]

- `R3_PROTOCOL.md` §4 specifies r−i = 0.25 and g−r = 0.6.
- `review574/code/r3_des.py` (`Chip.__init__`) uses `col = {"r": 0, "i": -0.25, "g": 0.6}`
  with `scale = 10^(-0.4 (zp-30)) · 10^(-0.4 col)`. This gives m_r = m_band + col, which means
  r−i = −0.25 and g−r = −0.6. Both signs are the reverse of the protocol. Codex's
  `subaru/validation/code/imaging.py` (`COLORS`) uses the physical sign.
- The archived numbers show the effect independently of the code. The two pipelines'
  5σ depths for the same eight DES exposures differ by +0.24 mag in r (median) and −0.30 mag in i.
  The r/i difference of 0.54 mag matches the expected 2 × 0.25 mag.
- The review's 24.75 for 2018 is the season peak at s = 2.1661. It converts the Gaussian
  amplitude (`rmag` in `r3_scan_true_A1.json`) to total flux using the median FWHM of 1.12″.
- In 2018 the inverse-variance mean uses two chips each in g, r and i. Weighted with the
  review's own per-chip depths, the inverted terms make the season flux too faint by
  **≈0.70–0.85 mag** for g−r = 0.65–1.0. The corresponding values are ≈0.21–0.28 mag in 2016 and
  ≈0.73–0.90 mag in 2017. With the signs corrected, the residual is below 0.07 mag. This
  estimate is approximate because the chips covering the peak and the template variance
  term were not stored.
- Implication [HYP]: with the colour terms corrected, the review's 2018 value would be roughly
  r ≈ 23.9–24.1. This agrees with Codex's joint 2018 value (23.73) to within the
  uncertainties of this estimate. The disagreement between Codex and the review appears to
  come mostly from this implementation error. A pixel rerun is required to confirm it (Step 1).
- Other uses of the code: the same scaling enters the A1 and A2 season S/N curves through
  the combination weights. Per-chip S/N does not depend on the scale, but the weighting of g and
  i chips does. Step 1 assesses the sensitivity of A2. No archived conclusion has been changed.

### 0.2 Codex value: measured at a search-selected peak [STAT]

- Codex's DES fluxes were measured at the position that maximised joint S/N within the
  frozen window (13 141 and 3 925 grid points). They are therefore selected upward
  fluctuations (Eddington and selection bias).
- Single-exposure 5σ depths are r-equivalent 23.4–23.9. The measured per-exposure mags of
  23.4–23.8 lie at the detection threshold.
- Codex's injections recovered 2 of 19 sources at r = 24.36 in 2016 and 0 of 13 in 2018. The
  search therefore finds an r ≈ 24.3 source only when noise raises it.
- Joint S/N at the peak was 7.70 in 2016 and 8.59 in 2018. An r = 24.3 source is expected to give
  5.3 and 5.0 at median depth (5.9 and 4.8 at the window's best depth). The excess is
  +1.8 to +2.4σ in 2016 and **+3.6 to +3.8σ in 2018**.
- The direction and approximate size of the 2016 offset fit selection. The 2018 excess is
  large for Gaussian noise. Heavy-tailed noise, partial blending with a residual, an
  underestimated noise level or variability could each contribute. The archive cannot
  distinguish these. This remains the open part of R-03.

### 0.3 Summary of Step 0

| Value | Source of bias | Direction | Size (approx.) |
|---|---|---|---|
| Review 24.7–25.0 | Inverted g/i colour terms; amplitude → total via median FWHM, no aperture correction | too faint | ≈0.7–0.85 mag (2018) from colour; PSF and aperture effects unquantified |
| Codex 23.4–23.8 | Flux measured at the search maximum in data at the detection threshold | too bright | ≈0.4–0.6 mag expected; 2018 is at the high end |

Neither DES value is a fixed-position measurement. Neither can be compared directly with
the other epochs.

## Plan

### Step 1. Reproduce both values from pixels (reproduction and debugging)

- Re-fetch the DES instcal CCDs and DQ masks listed in `subaru/des/results/observations.csv` and
  `review574/results/r3_des_exposures.json`. These are public NOIRLab products with MD5 checksums,
  a few GB in total. Verify against the stored checksums.
- Run copies of Codex's `scan.py`/`measure.py` and the review's `r3_des.py` in `$WORK`.
  Never run them in place. Reproduce 23.90/23.73 (joint) and 24.75 (2018 peak).
- Change only the review's colour signs and rerun. Record the change at the 2018 peak and the
  A2 statistic (M, blank p) as a sensitivity check.

### Step 2. Common fixed-position forced photometry (new code, config committed first)

Prior access: all DES exposures have already been inspected. The result is therefore a
reproducible measurement with a fixed method, not a blind test.

- **Positions:** fix the positions before measuring, using an orbit **without DES**: Euclid + DECam 2023 +
  Subaru 2020 + H200024, with a variant that adds CFHT 2017. Propagate the covariance and
  apply no centroiding or search. Use observer and timing conventions as in AGENTS.md.
- **Exposures:** all qualified DES 2016–2018 exposures in g, r and i. Include those without a
  detection, the 2016-12-05 exposure and DES 2017, which Codex did not use.
- **Calibration:** per CCD, in the native band, against Legacy Surveys DR10 or DES DR2 stars
  with fitted colour terms. Use a PSF model from stars (not a fixed Gaussian) and apply an
  aperture correction to total flux. Validate the code on catalogue stars of 22–24 mag in the
  same CCDs (required bias < 0.03 mag).
- **Static sources:** subtract templates built from other-season exposures only. Legacy
  Surveys DR10 includes these DES exposures and would partly subtract the target.
- **Errors and bias:** use ≥ 200 random blank positions per CCD for the empirical noise. Inject
  sources at the predicted position, offset by ±1σ of the positional covariance, to measure flux
  loss from position error.
- **Output:** per-exposure fluxes, including negative values. Report per-band, per-season
  inverse-variance means, colours (g−r, r−i) and reduced magnitudes
  H = m − 5 log10(rΔ) − βα, using geometry from the orbit.

### Step 3. Same pipeline on the other epochs, for a common scale

Measure HSC 2019 g (PDR3), HSC 2020 r2 (hscla-cache, no variance plane, so empirical noise
only), DECam 2023/2024, CFHT 2017 and Euclid VIS (VIS→r using the measured colours) with the
same code and calibration rules.

### Step 4. Assessment rules (fixed in config before Step 2 is run)

- Test whether the reduced magnitudes agree across epochs. Use χ² with an allowance for
  rotational variability (e.g. 0.15 mag) and a phase-coefficient prior.
- **R-03 resolved:** DES forced H agrees with the other epochs within 2σ.
- **DES fainter by > 3σ or consistent with zero flux:** the DES association is questionable. DES
  2016/2018 are in the adopted orbit, so refer the impact on the adopted orbit (R-02/R-11) to the
  owner. Show the DES-free fit for comparison.
- **DES brighter by > 3σ:** investigate blending, calibration and variability. Do not change the
  orbit.

### Records and documentation

Results go in this study (`results/MANIFEST.json`). If they warrant it, add a dated update
to R-03 in `docs/OPEN_ISSUES.md`, and update P1-574.md §4.5, STATUS and the English and
Chinese site pages. Record the review code error as a linked correction and leave
`archive/` unchanged.

## Data access

| Data | Access |
|---|---|
| DES / DECam instcal (NOIRLab), CFHT (CADC), Euclid (IRSA), Legacy Surveys | Public |
| HSC-SSP PDR3, HSCLA | Proxy-authenticated in this environment (`hsc-release`, `hscla`) |
| `Atlantis138/hscla-cache` | Private GitHub repository (needs to be added to the session) |

## Amendment 1 (2026-12-12, before any fixed-position target flux was computed)

- **Positions.** The orbit without DES and without CFHT 2017 predicts the DES epochs with an along-track
  σ of 4–6″, which is too large for fixed-position photometry (`no_cfht_sigma_major_arcsec` in
  `results/positions_des.json`). The primary positions therefore use the "variant" of Step 2, which adds
  the two CFHT 2017 positions supported by both analyses. This gives σ_major 0.06–0.23″. This orbit agrees
  with the adopted orbit (which includes DES) to within 0.29″ at every DES exposure.
- **Prior access.** Step 1 had already been run when this config was committed: both pipelines were
  reproduced from pixels and the review was rerun with corrected colour signs. Season-peak S/N and
  amplitudes near s ≈ 2.165 were therefore seen. No fixed-position flux at the positions in
  `results/positions_des.json` had been computed.
- **Development.** `code/forced.py` was debugged with `code/dev_check.py` on 2013 DES CCDs, where P1-574 is not
  detected, at dummy positions, and on Legacy Surveys stars. For PSF-type stars of 18–23 mag the flux
  ratio to the catalogue was 1.00 ± 0.03 per bin. Injections at the true position returned 1.000.
- **Configuration.** The settings and assessment rules are in [`config/config.json`](config/config.json),
  committed together with this amendment.

## Amendment 2 (2026-12-12, after the fixed-position fluxes were computed)

This amendment records choices made after the target fluxes had been seen. It does not change the
frozen assessment rule in `config/config.json`. Its consequences are assessed in `REPORT.md`.

- **Exposure quality cuts (post hoc).** The first joint fit (`results/combined_noqc.json`) had χ² 886.
  The excess came from 2024 exposures near a 14–14.6 mag star 3.8″ from the target and from exposures
  under cloud. `code/qc.py` (`results/qc.json`) excludes an exposure for either of two reasons:
  - Q1: a Legacy Surveys source brighter than 19 mag in the same band lies within 6″;
  - Q2: the bright-star photometry check is off by more than 0.10 mag, or the zero point is more than
    0.5 mag below the median for that band and epoch.

  These cuts remove 5 of 61 exposures, all from 2024 (241126 g/r, 250113 g/i, 250114 g). They remove
  no DES or DECam 2023 exposure, so the frozen comparison of DES with DECam 2023 does not depend on
  them; only the 2024 value does.
- **c4d_161205_020939 (2016 r).** The predicted position falls in the chip gap between S17 and S11.
  This was confirmed on the full exposure (MD5 verified), so the exposure has no measurement.
- **Additional analyses, not in the plan:**
  - per-band, colour-free reduced magnitudes (`code/perband.py`);
  - secondary references: archived Subaru 2020 r2, HSC 2019 g and Euclid VIS (`code/assess.py`);
  - a static-source check at the DES positions in Legacy Surveys DR10 residual images (`code/static_ls.py`;
    `code/static_check.py` was uninformative);
  - a sensitivity run without the position-error flux-loss correction (`combine.py --no-inject-correction`).
- **Correction to Step 0.** Step 0 suggested that peak selection (Eddington bias) of about 0.4–0.6 mag
  explained why DES looked bright. This was not borne out. The fixed-position DES fluxes are as bright
  as, or brighter than, the peak-selected Codex values.
