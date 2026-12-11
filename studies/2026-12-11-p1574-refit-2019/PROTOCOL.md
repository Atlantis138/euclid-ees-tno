# P1-574: orbit refit with the 2019 HSC-SSP epoch — protocol

- **Study ID:** 2026-12-11-p1574-refit-2019
- **Frozen:** 2026-12-11 (UTC), at the commit that adds this file.
- **Requested by:** the owner, on 2026-12-11. They asked to add the 2019 data to the orbit, after the H200024 study.
- **Question:** Are the 2019-11-01 positions consistent with the adopted 2016–2023 orbit when they are fitted with it, and how do the elements change?

## Already seen (disclose)
- The H200024 study (`studies/2026-12-11-p1574-h200024/`) gives:
  - the five ITF positions;
  - the six own pixel detections, with centroid offsets ≤ 0.28″ from the expected positions;
  - the 2016–2023 orbit's predictions, within 0.23″ of each ITF position and within 0.22″ of each expected visit position.
- So the 2019 positions are already known to be close to that orbit. **No refit including 2019 has been run.**
- The archived 2016–2023 fit: χ² 16.48 for 34 d.o.f.; a = 43.077 ± 0.006 au (`archived_fit`).

## Method
1. **Reproduction.** Copy `archive/euclid-ees/subaru/` (code and results; read-only source) to `$WORK`. Run `validation/code/refit.py` unmodified with the archived `added.json`.
   - The fit must reproduce the archived χ² to within 0.01 and a to within 1 × 10⁻⁵ au.
   - If it does not, the study stops and reports **"incomplete"**.
2. **F1 (the test).** Add the five ITF positions of H200024 to `added.json` and refit with the same code.
   - Times: the reported UTC.
   - Site label: `subaru2019`, with the same topocentre as `subaru`. A thin wrapper registers this label. Its only effect is that the 2019 rows do not share the 0.04″ inter-night term that the code applies to the 2020 Subaru rows.
   - σ per axis = hypot(0.12″, 0.8″ / (2.355 × S/N)), where S/N is the pixel S/N of the matching visit and 0.8″ is an assumed g-band seeing. This has the same form as the archived DES error model.
3. **F2 (descriptive).** Same as F1, but using the six own centroids at the warp DATE-AVG times instead of the ITF positions.

## Criteria for F1
- (i) Every 2019 residual after the fit satisfies |residual| / σ < 3 on each axis.
- (ii) Δχ² = χ²(F1) − χ²(reproduced fit) ≤ 23.21. This is the 0.99 quantile of χ² for 10 degrees of freedom.

| Verdict | Condition |
|---|---|
| **2019 consistent with the 2016–2023 orbit** | (i) and (ii) both hold |
| **tension** | either fails |
| **incomplete** | reproduction fails |

## Reported (descriptive)
- Elements and 1σ for the reproduced fit, F1 and F2.
- Element shifts in units of the archived σ.
- The change in the residuals of the earlier data.

Which fit to adopt for quoting is the owner's decision (as with R-02). This study does not change the adopted orbit.
