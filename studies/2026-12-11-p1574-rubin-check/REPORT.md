# P1-574 Rubin cross-check: report

- **Study ID:** 2026-12-11-p1574-rubin-check
- **Protocol:** `PROTOCOL.md` (frozen at c947ec6), with Amendments 1–3.
- **Run:** 2026-12-11 (UTC). Code: `code/rubin.py`. Inputs and hashes: `results/MANIFEST.json`.

## Summary

There is **no public record that Rubin has detected P1-574**. This is also not strong evidence that Rubin missed it: most of the public Rubin products do not reach P1-574's sky region or its brightness.

- The identity pre-check made earlier today already covered every Rubin observation reported to the MPC by 2026-12-11. That covers both designated objects and the Isolated Tracklet File (ITF), and found nothing at P1-574's position.
- The DP1 and DP2 fields lie 22° or more from P1-574's path.
- Seven pre-LSST LSSTCam visits (July 2025) contained P1-574's position. All were too shallow to detect it: the best was an r visit with a 5σ depth of 23.82, against an expected r ≈ 24.3.
- No X05 tracklet in the ITF lies within 1° of the path.
- SkyBoT (observer X05) gave one formal match: 2025 MA127 on 2026-08-15. It is an outer main-belt asteroid that Rubin discovered about 100° away, so it is not P1-574 (see below).
- The Fink alert cone searches returned nothing on any of the 336 nights. A later check showed that Fink has **no LSST alerts at all** within 1° of P1-574's path, or anywhere at RA 5–40° near Dec 0–10°. So this null tells us nothing about P1-574.
- **Formal verdict:**
  - frozen protocol: **Incomplete** (the frozen Fink control failed);
  - Amendment 2: **Incomplete** (its control failed too);
  - Amendment 3: **No Rubin record found** (control passed). The caveat above applies.

## Results by step

### Step 1: DP1 and DP2 fields (`results/fields.json`)

| Release | Data period | Nearest field to the path | Separation |
|---|---|---|---|
| DP1 (ComCam) | 2024-10-24 to 2024-12-11 | Low Ecliptic Latitude Field (37.86°, +6.98°) | 23.1° |
| DP2 (LSSTCam) | 2025-04-15 to 2026-01-31 | XMM-LSS deep field | 22.4° |

The DP2 named fields do not contain P1-574. DP2 also includes wide "WFD-like" visits; step 1b checks those visit by visit.

### Step 1b: visit coverage (Amendment 1; `results/coverage.json`)

Both public visit databases agree. These are `dp2_visits.db` (28 698 visits, 2025-04-25 to 2026-01-07) and `prelsst_20260619_visits.db` (83 986 visits, to 2026-06-20). Seven science visits contained the predicted position, on four nights, all from the template-building programme BLOCK-365:

| UTC | Band | 5σ depth | Expected mag |
|---|---|---|---|
| 2025-07-10 08:16 | r | 22.94 | 24.3 |
| 2025-07-10 08:17 | r | 22.84 | 24.3 |
| 2025-07-11 08:04 | z | 22.41 | 23.8 |
| 2025-07-11 08:05 | z | 22.44 | 23.8 |
| 2025-07-11 08:15 | z | 22.28 | 23.8 |
| 2025-07-22 07:59 | r | 23.82 | 24.3 |
| 2025-07-23 07:38 | z | 22.63 | 23.8 |

None reaches P1-574's expected magnitude. The deepest falls short by 0.5 mag. The expected magnitudes in other bands are an assumption: red TNO colours, g = r + 0.9, i = r − 0.3, z = r − 0.5.

**Not covered:** the LSST survey period after 2026-06-19. No public visit database for that period was found.

### Step 2: X05 tracklets in the ITF (`results/itf_x05.json`)

The ITF has 59 344 X05 observations dated 2025–2026. None lies within 1° of the predicted path; the nearest is 12.7° away.

### Step 3: SkyBoT from X05 (`results/skybot_x05.json`)

All 25 epochs were checked (HTTP 200), returning 1–13 objects each. There was **one formal match**, at 2026-08-15:

| Object | Class | V | Separation | Rate (obs / P1-574) | PA (obs / P1-574) |
|---|---|---|---|---|---|
| 2025 MA127 | MB>Outer | 23.9 | 106.5″ | 1.56 / 1.36 ″/h | 233.7° / 249.4° |

This is not P1-574 (`results/ma127_posthoc.json`):

- JPL SBDB gives an orbit with a = 3.15 au, e = 0.15 and i = 1.2°: a main-belt asteroid.
- Its orbit uses 27 observations, all from X05, between 2025-06-05 and 2025-07-29, at RA 20h45m–21h07m and Dec −14.7° to −16.1°. That is about 100° from P1-574, which was then near (17°, +7.7°).
- Its orbit quality code is U = 6. So its 2026-08-15 position is a one-year extrapolation of a 38-day arc, which happened to fall 107″ from P1-574's prediction.
- A main-belt asteroid and a TNO at about 40 au cannot share a set of observations. Their parallax and motion differ by orders of magnitude over a 38-day arc.

At the other 24 epochs, no returned object matched.

### Step 4: Fink public alerts

| Version | Control | Control result | Step-4 status |
|---|---|---|---|
| Frozen | Gonggong alert, 1-day window | not returned: alerts associated with known objects have `diaObjectId = 0` and are not searchable by cone | not checked |
| Amendment 2 | SN Ia `diaObject`, 1-day window | not returned: the API time filter does not behave as documented | not checked |
| Amendment 3 | single-detection `diaObject`, no time filter | returned, with its detection time | **checked** |

Under Amendment 3, 336 nights (2025-09-06 to 2026-12-10, solar elongation ≥ 60°) were queried. Each query was a date-free cone around the prediction at 04:00 UTC, radius 90″ plus the 3.44σ semi-major axis (about 230″). All 336 were checked (`results/fink_nights.json`). **Every query returned zero records of any kind**, so there were no candidates.

**Post-hoc check, not a test (`results/fink_density_posthoc.json`).** A zero on every night is only meaningful if Fink has LSST alerts in that region at all. Date-free 1°-radius cone searches at fixed points gave:

- (0°, 0°): 1283 alerts;
- (350°, 0°): 2343 alerts;
- (0°, +5°): 122 alerts;
- 15 points between RA 5° and 40° at Dec −5° to +10°, including six on P1-574's path: **0 alerts each**.

So the public alert stream does not yet cover P1-574's region. That is perhaps because Rubin has no difference-imaging templates there yet, or perhaps because the field has not been observed in the LSST survey period. The Fink null therefore has no power against a Rubin detection of P1-574.

### Deviations from the amendments

- Amendment 3 says to request `n = 5000` and to call a night "not checked" at that cap. The code sent no `n`: the API rejected large values in tests, and small values gave odd results. It treated a night as "not checked" at 100 records. Unfiltered queries elsewhere returned up to 2343 records, so the default cap is not 100. Every P1-574 night returned 0 records, so neither cap was reached, and this does not change the result.
- Post-hoc additions, run after all frozen and amended steps were complete, appear only as description:
  - the Fink density check;
  - the depth statistics below;
  - the 2025 MA127 lookup.

## Competition: how likely is an independent Rubin detection?

This part is descriptive and not a test.

**Brightness against depth.** P1-574's expected brightness is r ≈ 24.3. The pre-LSST science visits taken in 2026 (25–35 s exposures; `results/depth_posthoc.json`) reach these 5σ depths:

| Band | n visits | 10 % / median / 90 % depth | Fraction deeper than P1-574 |
|---|---|---|---|
| r | 7549 | 22.91 / 24.05 / 24.50 | 28 % |
| i | 20482 | 22.85 / 23.66 / 24.13 | 20 % |
| g | 3815 | 23.26 / 24.51 / 24.87 | 0 % |
| z | 9976 | 22.33 / 22.96 / 23.32 | 0.1 % |

So P1-574 sits at Rubin's single-visit limit. Only a good r or i visit (dark sky, good seeing) detects it at 5σ, and then barely. Hardly any visit reaches it with 0.5 mag to spare.

**What a discovery needs.** Rubin's moving-object pipeline needs detections on at least three nights within about 15 days, with two detections per night. Each detection must pass the 5σ threshold. For an object right at the limit, that sequence is possible in a good dark run, but it is not likely in any given lunation.

**Footprint.** P1-574 is near (15°, +7°) and moves slowly. That position is about 1° from the ecliptic. The LSST footprint covers the ecliptic there, through the main survey or the North Ecliptic Spur, so P1-574 will be imaged repeatedly every autumn season. The exact number of visits per season depends on the survey strategy, which was not modelled here. Rubin has already reported about 380 new TNOs, including faint ones. With ten years of visits, deeper templates and possible shift-and-stack searches, an eventual Rubin detection is likely. The timing cannot be predicted from public information: it could fall in the 2026 or 2027 season, or later.

**Status today.**
- No public record shows Rubin has detected it, or reported it to the MPC.
- The data that could contain an undetected faint signal are LSST survey images from 2026 onward. These are not public and not covered here; DP2 on 2026-12-15 will not include them.

**Discovery credit** is assigned by the MPC under its rules. Broadly, credit goes to the first observer to report the object on at least two nights in the opposition its orbit is based on. A single-night ITF tracklet does not count. Unreported archival detections do not establish priority. This study does not judge credit.

## Limits

- Fink alerts need S/N ≥ 5 in a difference image. Detections below that, and the restricted DP1/DP2 data themselves, are not covered.
- LSST-period visits (after 2026-06-19) are not covered by step 1b.
- The checks assume the frozen orbit snapshot. A large orbit error could put P1-574 outside the searched ellipses, but the earlier validation makes this unlikely.
- SkyBoT and the MPC files reflect what was reported by 2026-12-11.
