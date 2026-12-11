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
