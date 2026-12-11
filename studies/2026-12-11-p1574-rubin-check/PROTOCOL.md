# P1-574 Rubin cross-check: protocol

- **Study ID:** 2026-12-11-p1574-rubin-check
- **Frozen:** 2026-12-11 (UTC), at the commit that adds this file. No Rubin-specific query below had been run before that commit.
- **Requested by:** the owner, on 2026-12-11: "Have Rubin data or results been released? Did today's known-object check include them? If not, cross-check, and find out whether Rubin is in competition with me."
- **Question:** Is there any public record that the Vera C. Rubin Observatory (MPC code X05) has detected P1-574, and how likely is Rubin to detect it independently?
- **Already seen (disclose):**
  - The identity pre-check (`studies/2026-12-11-p1574-identity-precheck/`) used the MPC ITF downloaded 2026-12-11 05:46 UTC (all observatory codes, 2003–2026) and found only tracklet H200024 (T09, 2019). Its JPL/SkyBoT queries at 2025-10-15, 2026-10-15 and 2026-12-11 (geocentric) found no designated object. Rubin reports to the MPC, so these results already cover Rubin observations reported by that date. This study does not repeat them as tests.
  - A web search today found: Rubin Data Preview 1 (ComCam, late 2024) and Early Data Preview 2 (LSSTCam, April 2025 to January 2026) have been released to Rubin data-rights holders; full DP2 is scheduled for 2026-12-15; the LSST survey started in 2026; Rubin has reported many new TNOs to the MPC; a public alert stream is distributed through brokers. The Fink/LSST API (`api.lsst.fink-portal.org`) answers, with alerts from 2025-09-06. No Fink query has been run for P1-574.

## Inputs
- Orbit: the frozen 2020–2023 snapshot used by the pre-check (`archive/euclid-ees/subaru/validation/results/frozen_orbit.json`, 13 symmetric states), so that the uncertainty ellipse is the same as in the pre-check. Propagation with the pre-check's unmodified copies of `orbit.py` and `frozen.py` (DE440s; sha256 in config).
- The ITF file of the pre-check (`$WORK/itf/itf.txt.gz`, sha256 in the pre-check `results/MANIFEST.json`).

## Method
1. **Public Rubin releases (descriptive).** From the public documentation, list the DP1 and DP2 fields with centres, and compute the smallest separation between each field centre and P1-574's predicted path during the data period (DP1: 2024-10-24 to 2024-12-11; DP2: 2025-04-15 to 2026-01-31). The data themselves are restricted to data-rights holders and are not accessed.
2. **Rubin observations in MPC files (descriptive).** Count X05 observations in the ITF within 1° of the predicted geocentric path, per month. This shows whether Rubin reported anything near the path, not whether it detected P1-574.
3. **Designated objects seen from X05.** SkyBoT cone search (radius 0.1°, observer X05) on the 1st and 15th of each month in the observing seasons 2025-07-01 to 2026-01-31 and 2026-07-01 to 2026-12-11, at 04:00 UTC.
4. **Rubin public alerts (Fink).** For every night from 2025-09-06 to 2026-12-10 on which P1-574's solar elongation is at least 60°, run a Fink/LSST cone search around the prediction at 04:00 UTC, radius 90″ plus the 3.44σ semi-major axis, restricted to alerts first detected in that night (window 1 day). For every returned alert, compute the offset from the prediction at the alert's own time.

## Control
Before step 4, take one known Solar System object with Fink/LSST alerts (the first trans-Neptunian object found in the Fink SSO table, otherwise the first object with alerts), and run the same cone search at one of its alert positions and nights. If it does not return that alert, step 4 is reported as **not checked**. If a service fails for an epoch or night, that epoch or night is reported as **not checked**, never as "no object".

## Decision criteria
- Step 3: a returned object **matches** with the pre-check's rule: inside the 3.44σ ellipse widened by 30″, rate within 20 % and PA within 20°.
- Step 4: an alert is a **candidate** if it lies inside the 3.44σ ellipse widened by 5″ at its own time. Each candidate is then checked for a point-like source and for its magnitude (expected r ≈ 24.2 ± 1). Alerts within the search radius but outside the ellipse are listed, not counted.

| Verdict | Condition |
|---|---|
| **Rubin record found** | any step-3 match or step-4 candidate that passes the check |
| **No Rubin record found** | none, and the control passed |
| **Incomplete** | the control failed, or a service failed on any night or epoch |

"No Rubin record found" means only that nothing public as of today shows P1-574. It does not mean that Rubin never imaged or detected it: alerts need S/N ≥ 5, and Rubin data not yet released are not covered.

## Competition (descriptive, not a test)
Compare P1-574's brightness (r ≈ 24.2–24.4) with Rubin's single-visit depth and the survey footprint, and state what this implies for an independent Rubin detection. Discovery credit is decided by MPC rules; the study does not judge it.

## Amendment 1 (2026-12-11, before any coverage result was computed)

**Seen so far:** the DP1 and DP2 field tables (step 1) only. The Rubin survey-strategy pages link public visit databases:
`prelsst/dp2_visits.db` (28 698 visits, the DP2 input) and `prelsst/prelsst_20260619_visits.db` (all pre-LSST LSSTCam visits up to 2026-06-19), on `s3df.slac.stanford.edu/data/rubin/sim-data/`. They list each visit's time, band, footprint (`s_region`) and `fiveSigmaDepth`. Both were downloaded; only their schemas and row counts have been looked at.

**Added step 1b (descriptive, no new test).** For every visit in these databases, predict P1-574's position at the visit mid-time from the X05 site, and record whether it falls inside the visit footprint (`s_region`), with band and 5σ depth. Report, per night, the visits that contain P1-574 and how many have a 5σ depth fainter than P1-574's expected magnitude in that band. Expected magnitudes: r = 24.3, g = r + 0.9, i = r − 0.3, z = r − 0.5, u and y not counted (assumed red TNO colours; stated as an assumption). If a visit database for the LSST period after 2026-06-19 is publicly available, apply the same step to it; otherwise report that period as not covered.

This step says whether Rubin pointed at P1-574 deeply enough to detect it. It does not change the verdict rules of the frozen protocol.

## Amendment 2 (2026-12-11, after the frozen control failed; before any P1-574 query)

**What happened.** The frozen control (step 4) was run. No well-known TNO name used by the `sso` endpoint returned data except Gonggong ((225088) 2007 OR10, 12 Fink/LSST alerts; 2026 ED138, Eris and (136199) returned empty lists, so Gonggong was taken as "the first TNO found"). A cone search (radius 10″, one-night window) at Gonggong's alert of MJD 61359.025 returned **no** alert. The alert record shows why: alerts that Rubin associates with a known Solar System object carry `diaObjectId = 0`, and the cone search only searches `diaObject` records. **Under the frozen rule, step 4 is therefore "not checked".** That verdict stands for the protocol as frozen.

**Why the control was wrong, and the replacement.** An unknown moving object such as P1-574 would not be associated with a known Solar System object. Its detections would create new `diaObject` records, one per position, each first detected on the night of the detection. Those are exactly what the cone search returns. The frozen control tested the wrong kind of record. Replacement control (2b), run before any P1-574 query: take one non-moving `diaObject` from the Fink `explore` endpoint (class `TNS/SN Ia`, first row), get its first detection night from the `sources` endpoint, and run the step-4 cone search (radius 10″, window 1 day starting on that night). It must return that object. If 2b passes, step 4 is run as frozen, and its result is reported **under Amendment 2**, separately from the frozen verdict. A null result under Amendment 2 still cannot show that Rubin never detected P1-574 below the alert threshold.

## Amendment 3 (2026-12-11, after the amendment-2 control failed; before any P1-574 query)

**What happened.** Control 2b failed: the Fink cone search with a one-day `startdate`/`window` did not return the SN Ia `diaObject`, although a cone search without dates does. Further tests at that position (same session, no P1-574 query) showed that the time filter does not behave as documented for this use:
- with the default `kind` ("within"), no window returned the SN or a single-detection `diaObject`;
- with `kind = "across"`, the single-detection object 170050503475462838 (only detection MJD-TAI 61095.1636, 2026-02-23 03:55 UTC) was **not** returned for the window starting 2026-02-23, and **was** returned for the window starting 2026-02-24.
So, under Amendment 2, step 4 as written is also **not checked**.

**Replacement for step 4 (4c).** For every night of the frozen night list, run the cone search **without a time filter** (`n` = 5000), centred on the prediction at 04:00 UTC with the frozen radius. Keep only returned records whose detection time (`r:midpointMjdTai`, and `f:firstDiaSourceMjdTaiFink` for multi-detection objects) lies within ±0.6 day of that 04:00 UTC. For each kept record, apply the frozen candidate rule (3.44σ ellipse widened by 5″, at the record's own time). If any night returns 5000 records (the cap), that night is "not checked".
**Control 3c**, run first: a date-free cone search (radius 10″) at the single-detection object above must return it with its detection time. The result of 4c is reported under Amendment 3, separately from the frozen verdict and Amendment 2.
