# P1-574 supplement addendum (2026-12-11)

This folder was added **after** the research brief and its supplement were sent. The sent supplement (`brief/supplement/`) is unchanged; its `MANIFEST.json` hashes still hold.

| File | Contents |
|---|---|
| `P1-574_astrometry_ADES_draft.psv` | A **draft** ADES (PSV) file of the 20 positions used in the adopted 2016–2023 orbit: Euclid 2023 (11 single exposures, MPC code 273), DECam 2023 (1 stack, W84), DES 2016/2018 (4, W84) and Subaru 2020 (4 nightly stacks, T09). Built by `brief/code/make_ades.py` from `brief/supplement/astrometry.csv`; nothing is re-measured. |
| `MANIFEST.json` | SHA-256 of the input and output, and the row counts. |

Euclid is space-based. Its geocentric position (ICRF, km) at each `obsTime` is given in `pos1`–`pos3` with `sys = ICRF_KM`, `ctr = 399`. The positions come from JPL Horizons, spacecraft −680.

## Not ready for submission

The file is for exchange with experts. Before any MPC submission, the following must be settled:

- **Programme code and SARC verification.** Archival measurements must go through the MPC's Singletons and Archival Observations Committee, which issues a programme code per archive. None has been requested. The project has made no MPC submission.
- **`astCat` = `UNK`** for DES and Subaru. Those positions keep the archive images' WCS, whose reference catalogue was not recorded by the analysis. A Gaia DR3 check of the Subaru warps gave offsets ≤ 0.043″. Euclid and DECam 2023 were tied to Gaia DR3.
- **Stacked measurements.** Subaru 2020 and DECam 2023 are positions from stacked images, at the time assigned to the stack, and are marked `K`. A submission may prefer per-exposure positions.
- **Observers.** For Subaru the names are the surnames in the FITS `OBSERVER` keyword (programme `o20121`). For Euclid and DES they are given as collaborations. Who should be listed, and how, is to be agreed.
- **2019.** The 2019-11-01 HSC-SSP positions are not included. Five of them were reported by another observer (ITF tracklet H200024, see `brief/supplement/itf_H200024.txt`). The identification is supported by `studies/2026-12-11-p1574-h200024/`.
- **Format check.** The file has not been run through the official ADES validator.

## New results since the brief

- `studies/2026-12-11-p1574-h200024/REPORT.md`: in the HSC-SSP PDR3 images of 2019-11-01, P1-574 is detected in all six g visits, including one not in H200024. No static source is there.
- `studies/2026-12-11-p1574-refit-2019/REPORT.md`: the 2019 positions are consistent with the 2016–2023 orbit (largest residual 1.2σ). With them included, a = 43.0799 ± 0.0046 AU.
- `studies/2026-12-12-p1574-photometry/REPORT.md` (2026-12-12): supersedes the photometry note in `brief/supplement/MISSING.md`. The second analysis's DES r ≈ 24.7–25.0 came from a colour-sign error in its code. On a common Legacy Surveys calibration at fixed positions, DES gives H_r = 7.49 ± 0.09 and DECam 2023 7.62 ± 0.14 (consistent). The archived Subaru 2020 r2 magnitude (H_r 8.01 ± 0.07) is 2.8σ fainter than DES. Fitted colours: g−r = 1.14 ± 0.32, r−i = 0.40 ± 0.14.
- `studies/2026-12-12-p1574-subaru-photometry/REPORT.md` (2026-12-12): the Subaru 2020 frames re-measured on the same calibration give H_r = 7.84 ± 0.02 (consistent with DES under the study's rule). The archived r2 = 24.34 should not be compared with DECam r directly: the r2 → DECam r term is about 0.145 mag for g−r = 0.9, and the archived Gaussian-model flux is about 0.28 mag too faint. The four nights differ by up to 0.34 mag, possibly rotational variability.
