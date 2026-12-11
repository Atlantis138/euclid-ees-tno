# What is missing or not established

This lists things a reader might expect in this package that are not available, or that are uncertain.
Nothing has been filled in by estimate.

## Astrometry

- **Residuals of the 2023 positions.** The 2016–2023 fit stores residuals only for the Subaru, DES and CFHT
  positions. The residuals of the 11 Euclid exposures and the DECam 2023 position are not stored.
- **DECam 2023 exposure IDs.** The DECam position is a stack of r 4×120 s and i 4×120 s exposures from
  2023-12-31 01:20–01:46 UT (proposal 2022B-926258). The individual exposure IDs are not extracted here.
  The selection is done in `archive/euclid-ees/pipeline/25_decam_pilot.py`. The stack time (01:33 UT) is the midpoint;
  01:20 and 01:46 were tried as alternatives.
- **Subaru 2020 reference frame.** The Subaru positions keep the original HSC warp coordinates. A Gaia DR3 check
  found median offsets of −0.005″ to +0.023″ east and +0.030″ to +0.043″ north, with only 3–4 reference stars per
  night. This is absorbed in the error model, not corrected.
- **DES calibration.** The DES positions and magnitudes are calibrated against Legacy Surveys DR10, which may
  include the same DES exposures.
- **Euclid observatory code.** No MPC observatory code or spacecraft position is attached to the Euclid rows.
  The analysis used the JPL Horizons vectors of Euclid (body −680).
- **MPC/ADES format.** No observations have been formatted for, or submitted to, the Minor Planet Center.

## The 2019 tracklet

- The 2019 November 1 Subaru images have **not** been examined. The match rests only on the five reported
  positions and their agreement with the predicted path and rate.
- Who reported tracklet H200024, and under which programme, is not known. The ITF lines have no uncertainties.
- A separate search of Subaru r2 images from 2019 October 2 found no credible source. This result is limited by
  residuals of bright stars and does not set an upper limit.

## Archive coverage

- Only the Subaru r2 band was searched. Images in other HSC filters were not looked at.
- Subaru data from 2021 were not obtained.
- Access to Subaru data was through the HSC Legacy Archive, which often returned server errors. The main Subaru
  archive (SMOKA) was unavailable during this work and has announced a service suspension from December 2026.
- **Programme o20121.** The headers give PROP-ID o20121, OBJECT FSOC01 and observers Yoshida, Chang and Ito. This
  is consistent with the FOSSIL survey, but the link has not been confirmed from an official source.
- A JPL Small-Body Identification query for the CFHT 2004 epoch timed out repeatedly. That epoch was checked only
  with IMCCE SkyBoT.

## Photometry and significance

- The magnitudes are not on a common calibration. DES gives r ≈ 23.4–23.8, the second analysis
  r ≈ 24.7–25.0, and other epochs r ≈ 24.2–24.4. No colours are derived.
- S/N values are empirical. They are not converted to false-alarm probabilities, because the blank-window
  distributions are heavy-tailed. The cached HSC cutouts used in the second analysis lack variance planes.

## Orbits

- Elements and χ² are not stored for the frozen 2020–2023 snapshot made before the DES pixels were read.
  Only its state is given.
- The parameter covariances are in the internal parametrisation of the archived code. A covariance of the
  Cartesian state or of the elements is not stored. The element sigmas are linear propagations.
- The dynamical class (e.g. cold classical) has not been determined formally.
