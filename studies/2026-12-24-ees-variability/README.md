# Short-timescale variability in the Euclid Ecliptic Survey

Forced photometry of 532 trans-Neptunian candidates on public Euclid DR1 images, with injected constant sources as controls.

**Start here:** [Report](REPORT.md) · [报告（中文）](REPORT_zh.md) · [P1-417](P1-417.md) · [P1-417（中文）](P1-417_zh.md)

| Path | Content |
|---|---|
| [protocol.md](protocol.md), `config/config.yaml` | rules and parameters |
| [changes.md](changes.md) | dated decisions, failed attempts, exploratory additions |
| `frozen/v1`, `frozen/v2` | code and configuration as frozen before the main sample was measured, with UTC time and SHA-256. Local records, committed later. Their `protocol.md` is replaced by the published copy above |
| [results/targets.csv](results/targets.csv), [candidates.csv](results/candidates.csv) | 532 objects with tests, checks and reason; the 173 below the corrected threshold |
| `results/coverage.csv` | one status per object and exposure (9,329 rows) |
| `results/frame_flux.csv`, `visit_flux.csv`, `covariance*.{csv,npz}` | signed fluxes with errors and covariances |
| `results/population.json`, `lag_summary.csv`, `structure_function.csv`, `drivers.*` | group test, time windows, physical size, splits |
| `results/holdout_controls.json`, `null_checks.csv`, `injections*.csv` | control experiments |
| `results/completeness.csv`, `alias.csv`, `pixelcheck_summary.json` | what can be detected |
| `results/selection_effect.json`, `compare_summary.json` | effect of the original search; agreement with the supplied magnitudes |
| `results/recentre*`, `structure_exposure.csv`, `timescale.json`, `amplitude_distribution.json`, `periods.csv` | exploratory additions |
| `results/p1417/` | P1-417 |
| `results/MANIFEST.json` | 593 source exposures, and checksums of inputs that are not published |
| `config/inspection.csv`, `figures/evidence/` | image inspection verdicts; one page per selected object |

Flux is in microjansky and `VIS mag = 23.9 − 2.5 log10(flux)`. Times are mid-exposure MJD in UTC. Magnitudes are relative; the absolute scale is good to about 0.1 mag.
Coordinates in `coverage.csv` are predictions rounded to 0.0001°.

## Reproduce

The tables can be read and checked directly. A full run also needs supplied astrometry that is not published here; see [input_package/README.md](input_package/README.md).

```bash
python3 -m venv venv && . venv/bin/activate && pip install -r requirements.txt
python code/check_units.py                 # unit tests, no data needed
EES_WORK=/path/to/work ./run_all.sh        # needs positions.csv; about 25 GB of disk and 85 GB of transfer
```

Finished pieces are skipped, so the run can be restarted. Every step was run for the published results, but the script was not run once from an empty directory from start to end.
`tests.pkl` and the per-object caches are written by the run and are not stored here.

`s01–s07` data, coverage, PSF, registration, zero points · `s08–s10` controls, objects, field stars · `s11` P1-417 · `s12, s15` tests and robustness ·
`s13, s14, s16` detectability · `s17–s19` physical size, comparison, splits · `s20–s23, s34` figures and control tables ·
`s24–s29, s32–s33, s35–s36` exploratory work and contact sheets · `s30, s31` tables and checkpoint · `ees_*.py` shared modules, with the photometry in `ees_scene.py`.
