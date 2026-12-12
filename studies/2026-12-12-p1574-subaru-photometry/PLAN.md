# P1-574: independent Subaru 2020 photometry on the DES calibration — plan

- **Study ID:** 2026-12-12-p1574-subaru-photometry
- **Follows:** [`studies/2026-12-12-p1574-photometry`](../2026-12-12-p1574-photometry/REPORT.md) (R-03).
- **Type:** a technical cross-check with an assessment rule frozen before the target flux is measured.
  It is not blind: the values being compared are known (see "Prior access").

## Question

The DES study placed DES 2016–2018 and DECam 2023/2024 on one Legacy Surveys DR10 calibration:
DES H_r = 7.49 ± 0.09, DECam 2023 7.62 ± 0.14. The archived Subaru 2020-10-14 magnitude
(Codex, r2 = 24.341) corresponds to H_r = 8.01 ± 0.07, which is 2.8σ fainter than DES.

The question is whether this difference is in the object or in the measurement. Codex's value came from:
- a free-width Gaussian fitted to a stack of difference images;
- HSCLA warp cutouts with the header zero point (FLUXMAG0, 27.0), not checked against a catalogue.

## Data

- **Frames:** HSCLA la2020 CORR frames (single CCDs: image, mask and variance planes) from the directory
  tree `https://hscla.mtk.nao.ac.jp/archive/files/la2020/032{09,10,11,12}/HSC-R2/corr/`. Access uses
  the owner's HSCLA account, injected by the proxy; no credentials are stored.
- **Index:** `code/hscla_index.py` → `results/hscla_index.json`. It lists the visits of at least 60 s
  and finds the CCD that holds the predicted position: 24/24/8/7 visits of 150 s on 2020-10-14/15/16/17
  (CCD 029 on the first two nights, CCD 036 on the last two). `code/hscla_fetch.py` downloads them
  (63 files, ≈ 3.6 GB, kept in `$WORK`).
- **Positions:** the DES study's no-DES orbit (`nodes`: Subaru 2020-10-14 position, H200024, CFHT 2017;
  σ_major ≤ 0.05″ in 2020), projected to mid-exposure (HSC `DATE-AVG`, TAI) for the Subaru site with the archived `frozen.project`.
  The 2020-10-14 position was itself measured on these data. That fixes where to measure, not how bright.

## Method (`code/hsc_forced.py`, `code/hsc_combine.py`; settings in `config/config.json`)

1. **Per CCD.**
   - Pixels flagged BAD/SAT/CR/INTRP/EDGE/NO_DATA/SUSPECT/CROSSTALK/UNMASKEDNAN are excluded.
   - The residual background is removed with SEP, using a mesh of 16.8″ (the same angular size as for DES).
   - The WCS is shifted to Gaia DR3.
   - The ePSF is built from LS DR10 point sources with r = 18.0–22.5 that are isolated by 6″ and free
     of flagged pixels. The forced-photometry code is the DES study's, with stamp, fit and core-mask
     radii scaled to 0.168″ pixels.
2. **Calibration to DECam r.** The pooled LS stars of each night are fitted with
   r_LS = inst + zp_visit + c_night((g−r)_LS − 0.9).
   - The target is converted with g−r = 0.9 ± 0.1 (primary, the DES study's prior) or 1.14 ± 0.32
     (the colour fitted in the DES study).
   - The zero-point systematic of each night is the robust scatter of the per-star mean residuals
     divided by √N. It is added together with the colour-term terms.
3. **Target, method A (primary; the DES method).** PSF amplitude plus a constant at the fixed position,
   with LS neighbours within 6″ subtracted. Noise comes from 400 blank positions per visit. The flux
   loss from the position uncertainty comes from 150 injections.
4. **Target, method B (static-sky subtraction).** The same fit is made at the target's position in
   every visit of the night. The median over visits at least 85 minutes away (target absent there,
   at least 4 visits, scaled by zero point) is subtracted. Blanks are fixed sky positions differenced
   the same way. Only 2020-10-14 and -15 span enough time; on -16 and -17 the visits cover under an
   hour, so method B is not possible there.
5. **Reduced magnitude.**
   - Each night: weighted mean flux; H_r = m − 5 log(rΔ) − 0.14α, with geometry from the DES study's
     `combine.py`.
   - All nights: weighted mean, with each night's systematic treated as independent.

## Assessment (frozen in `config/config.json`)

- **Statistic.** z_DES = (H_DES − H_Sub) / √(σ_DES² + σ_Sub² + 0.15²), where H_DES = 7.49 ± 0.09 and
  H_Sub is the all-night value of the primary variant (prior colour, method A).
  - |z_DES| ≤ 2: the DES–Subaru tension is resolved.
  - 2 < |z_DES| ≤ 3: unresolved tension.
  - |z_DES| > 3: significant tension. If DES is brighter, investigate variability or calibration. The
    orbit is unchanged in every case.
- **Archived value.** It counts as reproduced if H_Sub(2020-10-14, primary) is within 0.15 mag of 8.01.
  Both measurements use the same pixels, so this is a method comparison, not a statistical test.
- **Method consistency.** On 2020-10-14 and -15, if |A − B| exceeds twice the σ of the difference,
  static contamination is flagged and B is preferred for that night.

## Diagnostics (planned, secondary)

- **D1, header calibration.** PSF fluxes of the same compact sources in the cached Codex warps
  (zero point 27.0, `hscla-cache`) and in the LS-calibrated CORR frames of the same visits.
- **D2, Gaussian-model flux loss.** The flux of a free-width Gaussian fit divided by the PSF flux, for
  stars on the CORR frames. Codex's photometry used a free-width Gaussian.
- **D3, nights.** Night-to-night χ² (rotation or variability) and the 2020-10-15…17 values against
  2020-10-14.

## Prior access and development

- **Known before this plan:** the archived Subaru value; the DES and DECam results; Codex's method
  (archived code and JSON).
- **Not done before this plan:** no target flux has been computed on the CORR frames, and the target
  pixels have not been displayed.
- **Development, without the target:**
  - `--dev` runs measured stars, blanks and injections only (`$WORK/hscla/dev_hsc.json`).
  - After the first dev run, the star ranges were widened from 18.5–21.5/22.0 to 18.0–22.5, because
    CCD 029 had fewer than 8 PSF stars in three visits.
  - The dev calibration gives colour terms c = −0.12 to −0.17 and per-night calibration scatter of
    0.02–0.09 mag; the zero-point systematic per night is 0.005–0.022 mag.
- **Start of measurement:** the target flux is measured only after this plan, the config and the code
  are committed.

## Amendment 1 (2026-12-12, after the target fluxes were computed)

- **Post-hoc analyses added to `code/hsc_diag.py`:**
  - control light curves of LS point sources with r = 23–24.5, measured in the same way as the target;
  - the correlation between target flux and seeing.

  Both were prompted by the night-to-night and within-night scatter of the target. D1–D3 were run as
  planned. D2 emulates Codex's estimator on stacks of stars, not of difference images.
- **No change** to the frozen rule, the primary variant or the settings.
