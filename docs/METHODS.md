# Methods

Near quadrature, Euclid’s acceleration produces measurable curvature in the apparent motion of distant objects. The survey uses that curvature to estimate distances. Ground-based images provide a second line of sight and, for P1-574, a longer time baseline.

[Survey results](RESULTS.md) · [Calibration and selection rules](CONSTRAINTS.md) · [Reproduction guide](REPRODUCIBILITY.md). Code paths below are relative to [the original analysis](../archive/euclid-ees/).

## 1. Data

| Dataset | Use | Access |
|---|---|---|
| Euclid DR1 EES, VIS stacks (STK, WGT, PSF; about 6.6 GB per observation) | Detection, astrometry | IRSA S3 `s3://nasa-irsa-euclid-dr1/dr1/VIS/<obsid>/`; metadata from ESA TAP `dr1.calibrated_frame` |
| Euclid VIS single exposures (DET, 7.3 GB, 144 quadrants × 3 layers) | Single-exposure astrometry; read by byte range (D8) | `dr1/VIS_QUAD/<obsid>/` |
| Euclid NISP Y/J/H calibrated frames | Forced photometry | `dr1/NIR/<obsid>/` |
| Gaia DR3 | Astrometric reference (proper motion propagated) | ESA Gaia TAP |
| JPL Horizons, SBDB; IMCCE SkyBoT; MPC ITF and `Distant.txt` | Known-object prediction and identification | public APIs |
| DECam (NOIRLab Astro Data Archive) | 2022B-926258 (2023-12-30/31); DES 2012B-0001 (2013–2018); 2024–2025 InstCal | `astroarchive.noirlab.edu` |
| Subaru HSC warps (HSCLA2020, hscPipe v8) | P1-574, 2019–2020 | HSCLA cutout API (credentials); cached in `Atlantis138/hscla-cache` |
| CFHT MegaPrime (CADC, SODA cutouts) | P1-574, 2003–2017 | CADC |
| Legacy Surveys DR10 | Static-source veto, templates, zero points | public cutout and catalogue services |
| JPL DE440s | Planetary ephemeris | `ssd.jpl.nasa.gov` (sha256 in `subaru/REPRODUCE.md`) |

## 2. Survey pipeline (Phases 0–1, `pipeline/01–23_*.py`)

1. **Inventory and prediction:** `01_inventory.py`, `02_predict.py`. TAP metadata, S3 listing, overlaps; known objects predicted with the Euclid observer (T-01).
2. **Download, extract, calibrate:** `14_survey.py` (drives `03`, `04`, `06`). SEP detection at 1.5σ with a minimum area of 4 px, 0.3″ aperture with measured aperture correction (T-08), per-observation Gaia astrometry with an optional cubic correction that is kept only if cross-validation improves the scatter by more than 5 %. Big files are deleted after extraction.
3. **Timing:** +9.3 s (T-02), from `05_timing.py`.
4. **Motion search:** `15_tiles.py` runs on 0.3° RA tiles. Static classification (rule A, S-02), Tier-1 linking with the acceleration model (S-03, T-04), and per-tile null tests (S-06) and fake objects (S-07).
5. **Collection and freezing:** `18_collect.py` converts row indices (S-09) and applies the identification rules (K-02), then the list is frozen.
6. **Reveal and vetting:** `19_reveal.py` and `19b_sheets.py`. Rules 1–4 (S-10 to S-13), with the eye-check log in `data/phase1_vet_eye.json`.
7. **Known-object recovery:** `07_recover.py --all`. Every loss gets a traced cause (G-06).
8. **Single-exposure astrometry and distance:** `16_single.py --phase1`. Windowed centroids, local affine fit to reference sources, error model T-06, validated on known TNOs (χ² p ≥ 0.01 required).
9. **Density:** `21_density.py`. Efficiency ε(m, v) from fakes, divided by 0.951 (rule 2) × 0.963 (wrel) over 16.01 deg² (S-07, S-08).

## 3. NISP photometry (`11_nisp.py`, `27_nisp.py`)

Forced 0.45″ aperture photometry at track positions interpolated to each frame (N-01).
Symmetric outlier rejection and "≥ 2 bands S/N ≥ 4" (N-03). Blank tracks are shifted 6–60″, and
single-frame injections calibrate purity per magnitude bin (N-04). The results are valid only
for the population (N-06) and say nothing about motion (N-05).

## 4. Parallax-line ranging with ground images (`ext_common.py`, `ext_bc_search.py`, `25_decam_pilot.py`, `26_decam.py`)

For each trial distance Δ, a 3-D uniform-motion model fitted to the Euclid positions predicts
where a ground station sees the object (E-01). Images are shift-stacked along the predicted
motion. A matched filter is sampled along the locus. Peaks that coincide with static
sources in Euclid VIS or LS DR10 are vetoed (E-02), and the flux must agree with VIS. The off-line
offset and the projected Δ follow. Blank windows (shifted loci) give the false-alarm rate.
Known TNOs test the recovery efficiency. Only two of six eligible controls were recovered in the full survey, so candidate matches remain doubtful.

## 5. Archival precovery and orbit fitting (`subaru/code`, `subaru/validation/code`, `subaru/des/code`)

- **Orbit model (T-11):** ICRF topocentric directions, light-time iteration, DE440s, Sun plus giant planets. Short-arc families come from a radial-velocity profile (bound orbits only).
- **Window prediction (O-02):** frozen covariance, a 3.44σ ellipse with a 0.25″ WCS floor, alternative-solution centres used as stress tests.
- **Image search:** PSF-matched filtering of background-subtracted images. Static templates come from other nights or from Legacy Surveys. Shifted and rotated control tracks are used. Pixel and template injections measure sensitivity.
- **Acceptance:** joint and per-group S/N thresholds; a point-source shape; no static counterpart; consistent flux; then a held-out prediction test before an epoch enters the fit.

## 6. Independent image and orbit analysis (`review574/code`)

Independent implementation: REBOUND IAS15 orbit with Horizons station vectors, checked
against Horizons for 2013 SE106 to within 0.004″ (R2). A line of variations (LOV) is built from the 2020
and 2023 data only. Each season is blind-scanned along the LOV with fixed-position PSF photometry.
Blank controls are made by whole-LOV shifts, and wrong-orbit controls by shifting the 2020 data 3″ (R4).
Protocols are frozen in `R3_PROTOCOL.md`, with the amendments disclosed (O-04 to O-08).

## 7. Known methodological limitations

- Track arcs within the EES last only 4–18 h, so EES cannot give orbits (`RESULTS.md §6`).
- Distances from curvature are biased low when selected on significance (P0 report §3.6).
- Static vetoes based on catalogues leave heavy-tailed residuals (`RESULTS.md §6`).
- The DECam control samples included blended objects (E-09). The recovery criteria did not account for VIS→r colour.
- Fake-object efficiencies omit losses to diffraction spikes (`RESULTS.md §3`).
