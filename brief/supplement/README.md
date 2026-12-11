# P1-574 research brief: supplementary data

This folder supports the research brief `brief/Peng_2026_Euclid-EES_slow-movers_P1-574.pdf`. Every file is built by
`brief/code/make_supplement.py` from data already in this repository; nothing here is a new measurement.
`MANIFEST.json` lists the SHA-256 of each input and output file. `MISSING.md` lists what is not available.

| File | Contents |
|---|---|
| `astrometry.csv` | All 30 positions of P1-574 discussed in the brief, one row per position, with time, site, uncertainty, magnitude, exposure and whether the position is used in each orbit fit. |
| `orbits.json` | Four orbit solutions: the 2016–2023 orbit quoted in the brief, the 2004–2023 alternative, and the two frozen 2020–2023 orbits used for the prediction tests. Each has its epoch, Cartesian state, and where stored, elements, χ² and covariance. |
| `subaru2020_visit_predictions.csv` | The 66 Subaru HSC r2 visits of 2020 October 14–17 that cover the object, with the predicted position of P1-574 at mid-exposure from the 2016–2023 orbit. This is meant for a direct look at the pixels. |
| `observation_index.csv` | The image files behind each epoch: Euclid observation IDs, the DECam 2023 stack, Subaru visits with HSC Legacy Archive folders, DES exposures and CFHT exposures. |
| `itf_H200024.txt` | The five MPC 80-column lines of the unlinked 2019 November 1 tracklet (MPC Isolated Tracklet File). |
| `subaru2020_headers.json` | Header keywords (PROP-ID, OBSERVER, OBJECT, filter) from one CORR file per night of the 2020 Subaru data. |

## Conventions

- Times are UTC. Euclid times are mid-exposure. Subaru and DES/CFHT times are those of the stored measurement.
  For the Subaru nights this is the time assigned to the night's stacked difference image.
- RA and Dec are in degrees in the ICRS / Gaia frame, as stored by the analysis. `sigma_arcsec` is the per-axis
  1σ used in the orbit fit. Some sites have an additional correlated term; see `note`.
- Orbit states are barycentric, with ICRF equatorial axes, in au and au/day, at epoch `t0_tdb` (TDB, JD).
  Propagation used the Sun and the four giant planets from DE440s, with light time. Elements are heliocentric
  osculating elements at `t0`, ecliptic J2000.
- The 2016–2023 orbit uses Euclid (11 single exposures), one exploratory DECam position from 2023 December 31,
  Subaru 2020 (4 nights) and DES 2016/2018 (4 positions). CFHT 2004 and 2017 enter only the 2004–2023 alternative.
  The 2019 tracklet is not used in any fit.

## Rebuilding

```
python brief/code/make_supplement.py --kernel <path to de440s.bsp>
```

The kernel SHA-256 is recorded in `MANIFEST.json`. As a check, the script reproduces the stored Subaru residuals
of the 2016–2023 orbit with the same propagation code. The largest difference is recorded in the manifest.

## Where the numbers come from

The archived analysis is in `archive/euclid-ees/`. The Euclid search is in `data/` and `pipeline/`. The Subaru 2020
recovery is in `subaru/`, the independent check of the Subaru nights in `subaru/validation/`, and the DES/CFHT
recovery in `subaru/des/`. The second independent analysis is in `review574/`. The identity check and the 2019
tracklet are in `studies/2026-12-11-p1574-identity-precheck/`.
