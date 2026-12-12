# P1-574: independent Subaru 2020 photometry on the DES calibration — report

- **Study ID:** 2026-12-12-p1574-subaru-photometry
- **Plan:** [`PLAN.md`](PLAN.md). The plan, code and assessment rule were frozen at `e21b7f2`, before any
  target flux was computed. Amendment 1 records the post-hoc analyses.
- **Run:** 2026-12-12 (UTC). Inputs, with SHA-256, are listed in [`results/MANIFEST.json`](results/MANIFEST.json).
- **Follows:** [`studies/2026-12-12-p1574-photometry`](../2026-12-12-p1574-photometry/REPORT.md), which left
  the archived Subaru 2020 magnitude 2.8σ fainter than DES.

**Question and main finding.** Is the 2.8σ difference between DES and the archived Subaru 2020 magnitude
real? Mostly not.

- Measured independently on the HSCLA CORR frames, with the same Legacy Surveys calibration and the same
  fixed-position PSF photometry as DES, Subaru 2020 gives **H_r = 7.84 ± 0.02** (four nights, 63 visits).
- The frozen rule gives **z_DES = −1.97**, so the tension is **resolved**, but only just.
- The archived value (H_r 8.01) is **not reproduced**: on the same night the new value is 0.29 mag brighter.
  Two measurable effects explain this:
  - the r2 → DECam r conversion was omitted, worth about 0.15 mag;
  - Codex's Gaussian-model flux recovers only 77% of the flux of point sources, so it is about 0.28 mag too faint.
- The main remaining uncertainty is P1-574 itself. **The nights differ by up to 0.34 mag** (2020-10-15 is
  fainter; about 0.25 mag after a post-hoc local calibration), with weaker evidence of change within nights. This is consistent with a rotational light curve
  but could also be an unidentified systematic.

**Type of work.** A technical cross-check whose rule was frozen before measurement. It is not blind: the
compared values were known.

## Data and method

- **Frames** ([`code/hscla_index.py`](code/hscla_index.py), [`code/hscla_fetch.py`](code/hscla_fetch.py),
  [`results/hscla_index.json`](results/hscla_index.json)).
  - 63 HSCLA la2020 CORR frames: single CCDs with image, mask and variance planes, HSC-r2, 150 s.
  - Visits per night: 24 on 2020-10-14 and 24 on -15 (CCD 029); 8 on -16 and 7 on -17 (CCD 036).
  - Downloaded from the HSCLA directory tree with the owner's account, which the proxy injected; no
    credentials are stored.
- **Positions.** The no-DES orbit of the DES study (σ_major ≤ 0.05″), projected to HSC `DATE-AVG` (TAI → UTC).
- **Photometry** ([`code/hsc_forced.py`](code/hsc_forced.py)). The DES study's forced-photometry code,
  with an HSC reader and radii scaled to 0.168″ pixels:
  - ePSF from Legacy Surveys DR10 point sources of r = 18.0–22.5;
  - **method A**: fixed-position PSF flux with LS neighbours subtracted;
  - **method B**: the same fit minus the median over visits at least 85 minutes away, where the target is absent;
  - noise from blank positions; flux loss by injection (0.98–0.995).
- **Calibration** ([`code/hsc_combine.py`](code/hsc_combine.py)). Per night:
  r_LS = inst + zp_visit + c((g−r) − 0.9), fitted to 14–22 stars and 115–330 measurements.
  - Colour term c = −0.12 to −0.17 per mag of g−r.
  - Zero-point systematic 0.005–0.022 mag per night.
  - Target colour g−r = 0.9 ± 0.1 (primary) or 1.14 ± 0.32.
  - Reduced magnitudes use the DES study's geometry, with β = 0.14.
- **Assessment** ([`code/hsc_assess.py`](code/hsc_assess.py)) and diagnostics
  ([`code/hsc_diag.py`](code/hsc_diag.py)) as in the plan.

## Results and evidence

### Frozen assessment

| Night (2020) | Visits | r (DECam-equivalent) | H_r, method A | H_r, method B | S/N | χ² / d.o.f. within the night |
|---|---|---|---|---|---|---|
| 10-14 | 24 | 24.05 | **7.72 ± 0.02** | 7.78 ± 0.03 | 57 | 90.4 / 23 |
| 10-15 | 24 | 24.40 | **8.06 ± 0.04** | 8.01 ± 0.04 | 44 | 55.7 / 23 |
| 10-16 | 8 | 24.11 | **7.77 ± 0.05** | — (span < 85 min) | 20 | 9.2 / 7 |
| 10-17 | 7 | 24.06 | **7.72 ± 0.07** | — | 17 | 4.0 / 6 |
| **All nights** | 63 | | **7.837 ± 0.018** | | | nights: 73.1 / 3 |

The errors combine statistical noise with each night's zero-point and colour-term systematics. The
geometric term 5 log(rΔ) + 0.14α is 16.33–16.34 on all four nights.

- **[CALC] Method consistency.** Paired per-visit differences A − B are +1.8σ on 10-14 and −1.1σ on 10-15.
  Neither is flagged, so method A is kept on every night.
- **[STAT] DES.** z_DES = (7.49 − 7.837) / √(0.09² + 0.018² + 0.15²) = **−1.97**, verdict **resolved**
  (|z| ≤ 2), close to the threshold. With the fitted colour (g−r = 1.14), H_Sub = 7.80 ± 0.03 and z_DES = −1.74.
- **[CALC] Archived value.** On 2020-10-14 the new value is 7.72 against the archived 8.01, a difference
  of −0.29 mag. This exceeds the 0.15 mag limit, so the archived value is **not reproduced** (same pixels;
  a difference of method).

### Why the archived value is fainter (D1, D2)

- **[CALC] D1, header calibration.** Aperture magnitudes (2.5″) of 72 compact source measurements were
  compared between the cached Codex warps (zero point 27.0 from FLUXMAG0) and the LS-calibrated CORR
  frames of the same visits.
  - The warp magnitudes are fainter by **0.145 mag** (robust scatter 0.022).
  - Most of this is the r2 → DECam r colour term at g−r = 0.9: c(0 − 0.9) ≈ +0.11 for c ≈ −0.12.
  - The DES study compared the archived r2 magnitude directly with DECam r, without this conversion.
- **[CALC] D2, Gaussian-model flux.** Codex's estimator is a free-width Gaussian plus a constant, fitted
  within 2″ on a stack. Applied to stacks of LS point sources, it recovers **0.76–0.80** of the catalogue
  flux, which is 0.24–0.30 mag too faint. The PSF fit used here recovers 1.00–1.04.
- **[CALC] Together.** The two effects predict that Codex's value, converted to DECam r, should be about
  0.43 mag brighter (24.34 → ≈ 23.91). The new measurement is 24.05 (A) or 24.11 (B). The two effects
  therefore account for more than the observed 0.29 mag. The remaining ~0.15 mag was not traced. One
  likely reason is that D2 was emulated on stars, whereas Codex fitted stacked difference images of a
  moving source.

### Variability (D3; control-star test post hoc)

- **[STAT] Between nights.** χ² = 73 for 3 degrees of freedom, driven by 2020-10-15 (0.34 mag fainter
  than 10-14).
  - The 10-15 calibration has the largest star-to-star scatter (0.09 mag), but its faint-star check
    passes, and its systematic error (0.022 mag) is included.
  - **[CALC]** Stars near the target's position on CCD 029 near the top edge are measured fainter than
    the night's calibration predicts: −0.11 mag median within 600 px (27 measurements) and −0.06 within
    1000 px (82). On 10-14 the same check gives +0.01 and 0.00.
  - Calibrating locally (post hoc) would therefore make 10-15 brighter by 0.06–0.11 mag. The night
    difference would shrink to about 0.23–0.28 mag but not vanish. The 10-15 zero-point systematic is
    probably closer to 0.1 mag than the 0.022 mag used in the frozen errors.
- **[STAT] Within nights.** χ²/d.o.f. is 3.9 on 10-14 and 2.4 on 10-15, against medians of 0.86–1.18
  for 94–202 field stars of r = 23–24.5 measured the same way. Only **4% and 6%** of those controls reach
  the target's value, so the evidence for variation within a night is moderate.
  - On 10-14, method A rises while the target passes 1.3–2.5″ from an r = 22.3 source (10:45–11:43 UTC);
    method B, which cancels static sources, shows a smaller change (χ² 43/23).
  - On 10-15, both methods rise from about 0.13 to 0.21 nmgy over three hours.
- **[STAT] Seeing.** The correlation of target flux with seeing (−0.50 on 10-14, +0.28 on 10-15) lies
  within the range of the controls: 21% and 49% of them have |r| at least as large.
- **[HYP]** Taken together, P1-574 probably varied by about 0.3 mag over these four nights. That is twice
  the 0.15 mag rotation allowance used in both studies. A larger allowance would reduce every z in the
  cross-epoch comparison. The data do not give a period.

### Updated cross-epoch picture (post hoc; secondary references as in the DES study)

| Epoch | H_r | Source |
|---|---|---|
| DES 2016–2018 | 7.49 ± 0.09 (seasons 7.18 / 7.73 / 7.54) | DES study |
| HSC-SSP 2019-11-01 (g → r) | 7.54 ± 0.34 | DES study |
| **Subaru 2020-10-14…17** | **7.84 ± 0.02** (nights 7.72–8.06) | this study (replaces archived 8.01) |
| DECam 2023-12-30/31 | 7.62 ± 0.14 | DES study |
| DECam 2024-10 to 2025-01 | 7.83 ± 0.20 | DES study |
| Euclid VIS → r | 7.95 ± 0.21 | DES study (assumed VIS − r) |

All epochs lie within 7.5–8.0. Their spread is comparable to the night-to-night variation in the Subaru data.

## Limitations and implications

- **Not independent data.** These are the same Subaru exposures that Codex measured. The study checks
  the photometry; it is not a new detection test. Only nights 10-14 and 10-15 allow method B.
- **The verdict is close to the threshold** (z = −1.97). It depends on the 0.15 mag allowance, and these
  data suggest the true variability is larger.
- **Calibration.** About 14–22 LS stars per CCD. The 10-15 calibration has a 0.09 mag scatter between stars
  and a 0.06–0.11 mag offset near the target's position. Giving 10-15 a 0.1 mag systematic (post hoc), with or without
  the local shift, makes the all-night value 7.74–7.75 ± 0.02 and z_DES −1.4 to −1.5. The verdict does not change.
- **Unexplained part.** D1 and D2 explain the sign and size of the archived offset, but about 0.15 mag
  was not traced exactly.
- **Data access.** The CORR frames can be fetched again from HSCLA with an account. They are not in a
  project cache; the manifest lists their URLs and SHA-256.
- **What this changes.**
  - The archived Subaru 2020 r2 = 24.34 should not be compared with DECam r without the colour term and
    the Gaussian-flux correction.
  - The 2.8σ DES–Subaru tension noted under R-03 is resolved under the frozen rule.
  - A possible ≈ 0.3 mag variability of P1-574 is a new open point. Measuring it needs dense
    same-night photometry.
  - The orbit and the discovery claim are unchanged.
