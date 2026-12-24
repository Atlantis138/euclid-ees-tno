# Input package: what is here and what is not

| File | Status | Content |
|---|---|---|
| `data/inv.json`, `data/geom.json` | published | long VIS exposures of the survey (file, start, exposure time) and their approximate footprints, from the public archive |
| `data/targets.csv` | published without submission identifiers | the 532 objects by P1 name, batch, role and Phase 1 status |
| `data/positions.csv` | **not published** | supplied astrometry, 7,380 rows |
| `data/plan.csv` | **not published** | approximate pixel positions derived from it |
| `data/compare_only.csv` | **not published** | supplied magnitudes, opened after the freeze and used only by `s18_compare.py` |

The unpublished files are not this project's own measurements. Their SHA-256 and sizes are in `../results/MANIFEST.json`, so a copy can be checked.

`s02_coverage.py` and every later step that fits a motion need `positions.csv`, with the columns
`id, target, batch, visit, dithers, quad1, x0, y0, utc, ra_deg, dec_deg, rmsRA_as, rmsDec_as, rmsCorr, exp_s`.
Phase 1 stack positions of the same tracks are public in `archive/euclid-ees/data/phase1_tracks.json`. They could stand in for it, but this was not tested and would not reproduce the numbers exactly.
