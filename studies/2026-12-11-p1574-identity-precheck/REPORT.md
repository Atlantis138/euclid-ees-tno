# P1-574 identity pre-check before external contact: report

- **Protocol:** `PROTOCOL.md`, frozen at commit `eb55773`; amendment 1 (post hoc) at `384e816`.
- **Verdict under the frozen criteria:** **Possible MPC unlinked observations.** One tracklet in the
  MPC Isolated Tracklet File (ITF) matches. No designated or numbered object matches at any epoch that was checked. The designated-object check is **incomplete** at one epoch: at CFHT 2004 (disputed, not claimed) the JPL query timed out on every retry, while SkyBoT answered with no match.
- **Post-hoc analysis (amendment 1, labelled, G-03):** the archived 2016–2023 orbit state predicts
  that tracklet to **0.10″**.

## Results

### 1. Propagator check (control) — passed
**[CALC]** The unmodified copies of `orbit.py` and `frozen.py` reproduce the archived frozen
predictions for 2020-10-14 (Subaru held-out night), 2024-01-01 and 2025-12-31 (DECam) to
better than 10⁻¹¹″ (`results/sanity.json`). The row for 2025-12-31 was used because
`frozen_ephemerides.csv` has no row for 2025-12-30 (the date written in `config.json`; see Deviations).

### 2. MPC Isolated Tracklet File
Input: `itf.txt.gz` downloaded 2026-12-11 05:46 UTC (Last-Modified 2026-12-11 05:27 UTC;
129 545 645 bytes; sha256 `f310bece2d7226de3af54fb1d381f9e1c6d7ff605b4d9370a3b3a33e633e3479`).
8 760 764 observations from 2003–2026 were parsed; 5 666 lie within 1° of the predicted path.

**[CALC]** Ten tracklets have at least one observation inside the widened frozen-orbit ellipse.
In the early years that ellipse is very large: its 3.44σ semi-major axis is about 1 400–3 100″ in 2003–2010.
Nine are rejected by the rate test: they move at 7–41″/h, against P1-574's predicted ≈ 2–3″/h.
**One tracklet matches:**

| Field | Value |
|---|---|
| Observer-assigned ID | `H200024` (no MPC designation; isolated tracklet) |
| Observatory | **T09, Subaru Telescope, Maunakea** (MPC `ObsCodes.html`) |
| Programme code (col. 14) | `4` |
| Date | 2019-11-01, 5 observations from 07:18 to 11:38 UTC (4.3 h) |
| Band, magnitudes | g, 24.4–25.4 (as reported) |
| Measured motion | 2.58″/h at PA 247.9° |
| Predicted motion (frozen orbit) | 2.53″/h at PA 246.6° |
| Offset from frozen 2020–2023 prediction | 9.1″, almost exactly along-track (E −8.4″, N −3.6″), against a 1σ along-track uncertainty of ≈ 10″ in 2019 |

The raw 80-column lines are in `results/itf.json` and `results/posthoc_tracklet_H200024.json`.

**[OBS]** The project has never used Subaru data from 2019-11-01. The only 2019 Subaru epoch it
examined is 2019-10-02, which gave no position (`docs/P1-574.md` §2). It has submitted nothing to the
MPC (G-09). The tracklet was therefore measured and reported by someone else, from images the
project never analysed.

### 3. Post hoc (amendment 1): offset of H200024 from the longer-arc orbits
**[CALC, post hoc]** Nominal positions from the archived orbit states, with no refit
(`results/posthoc_tracklet_H200024.json`):

| Orbit state | Mean offset (E, N) | Separation |
|---|---|---|
| Frozen 2020–2023 (used for the verdict) | (−8.39″, −3.57″) | 9.11″ |
| **2016–2023, project-quoted (R-02)** | (+0.05″, +0.09″) | **0.10″** |
| 2004–2023 (Codex; not claimed) | (−0.03″, +0.10″) | 0.11″ |

The five individual offsets from the 2016–2023 state are all ≤ 0.23″.

**[HYP]** A 2019 position measured independently and predicted to 0.1″ by an orbit fitted only to
other epochs strongly suggests that H200024 is P1-574. If so, it is independent support both for
the object's reality and for the 2016–2023 linkage. No chance-coincidence probability was computed,
so this is an interpretation, not a statistic. The g magnitudes (≈ 24.9 mean) against r ≈ 24.2
would imply g − r ≈ 0.7, which is ordinary for a red TNO. That is also unverified: the photometry
was reported by others and there are no colour errors.

### 4. Designated and numbered objects (JPL sb_ident, SkyBoT)
**[CALC]** Queries ran on 2026-12-11, against the JPL and IMCCE databases as of that day (`results/sbident_skybot.json`). Each field is ±0.1° (sb_ident) or 0.1° radius (SkyBoT) around the frozen-orbit prediction.

| Epoch | Code | Predicted rate ("/h) | sb_ident (HTTP, n) | SkyBoT (HTTP, n) | Nearest returned object (separation / rate) | Matches |
|---|---|---|---|---|---|---|
| Control: archived 2020-10-14 field | 568 | 2.96 | 200, 7 | 200, 6 | 2020 SY52, 102″ / 33.3″/h | 0 |
| CFHT 2004 (disputed) | 568 | 3.02 | **timeout (4 tries), not checked** | 200, 1 | 2019 FE3, 339″ / 35.2″/h | 0 |
| DES 2016 | W84 | 2.82 | 200, 4 | 200, 3 | 2025 FV25, 181″ / 26.9″/h | 0 |
| CFHT 2017 | 568 | 2.98 | 200, 10 | 200, 6 | 2011 GL47, 108″ / 33.5″/h | 0 |
| DES 2018 | W84 | 2.87 | 200, 4 | 200, 2 | 489559 (2007 TV2), 56″ / 28.4″/h | 0 |
| Subaru 2020-10-14 | 568 | 2.96 | 200, 7 | 200, 6 | 2020 SY52, 102″ / 33.3″/h | 0 |
| Subaru 2020-10-17 | 568 | 2.92 | 200, 4 | 200, 2 | 2015 RQ331, 154″ / 31.2″/h | 0 |
| Euclid 2023-12-30 (geocentric) | 500 | 0.19 | 200, 10 | 200, 6 | 102230 (1999 TA18), 177″ / 36.6″/h | 0 |
| Predicted 2024-10-15 | 500 | 2.96 | 200, 3 | 200, 3 | 879110 (2013 PJ96), 169″ / 32.4″/h | 0 |
| Predicted 2025-10-15 | 500 | 2.97 | 200, 3 | 200, 2 | 862746 (2014 QA568), 185″ / 35.1″/h | 0 |
| Predicted 2026-10-15 | 500 | 2.98 | 200, 3 | 200, 5 | 2018 HE2, 70″ / 66.9″/h | 0 |
| 2026-12-11 (today) | 500 | 1.18 | 200, 11 | 200, 8 | 2026 TU90, 83″ / 23.5″/h | 0 |

The control field returned the expected known asteroids, so both services were working. Every
object returned anywhere moves at 23–67″/h, an order of magnitude faster than P1-574, typical of
main-belt asteroids. **No designated or numbered object, including any designated in 2024–2026
(for example by Rubin), matches P1-574 at any checked epoch.**

### 5. Provenance of the archival images
| Epoch | Source | Programme | PI / project | Status |
|---|---|---|---|---|
| CFHT 2004-09-12/14 | CADC `caom2.Observation` | 04BL06 | CFHTLS Very Wide ("A very wide shallow survey") | **[OBS]** |
| CFHT 2004-07-14 | CADC | 04AT03 | Tzi-hong Chiueh, *Galaxy Clusters as a Dark Energy Probe* | **[OBS]** |
| CFHT 2017-09-22 | CADC | 17BC09 | Brett Gladman, OSSOS (*Resonant amplitude libration measurement in the OSSOS sample*) | **[OBS]** |
| CFHT 2017-11-22 | CADC | 17BF14 | Jean-Marc Petit, OSSOS (same title) | **[OBS]** |
| DES 2016, 2018 | archived NOIRLab metadata | 2012B-0001 | Dark Energy Survey | **[OBS]** |
| Subaru HSC 2020-10-14…17 | CORR frame headers in HSCLA (one per night; `results/subaru2020_headers.json`) | **PROP-ID `o20121`** | OBSERVER `[GERS] Yoshida, Chang [Zoom] Ito`; field name `FSOC01` (all four nights) | **[OBS]** for the header values. **[HYP]** The programme is consistent with FOSSIL (*Formation of the Outer Solar System: An Icy Legacy*), a Subaru HSC intensive survey of outer-solar-system small bodies with PI Fumi Yoshida and team member Chan-Kao Chang, but no official table mapping `o20121` to FOSSIL was found. The earlier lead S20B-081 does not apply. |
| Subaru HSC 2019-11-01 (ITF tracklet) | ITF | programme code `4` at T09 | **not determined** | [HYP] The observer-ID pattern (`H` + digits) and the volume (872 287 ITF observations from T09 with `H`-prefixed IDs, almost all with programme code `4`) fit a high-volume HSC moving-object programme. One candidate is the COIAS citizen-science project, whose candidate IDs reportedly start with "H" (secondary source). Not verified. The MPC programme-code list returned HTTP 404. |

**[HYP]** The Subaru 2020 images, the project's strongest evidence, were taken by a team that surveys outer-solar-system objects, and the field name `FSOC01` suggests a dedicated survey field. That team may have detected P1-574 in its own data. This is not known. The CFHT 2017 images come from OSSOS follow-up programmes. OSSOS is a TNO survey
collaboration that knows these images well. Its members are natural people to consult, but the
project's known-object checks show that P1-574 is not an OSSOS object.

## Deviations from protocol
- `config.json` names a `frozen_ephemerides.csv` row for 2025-12-30. The file has rows every 2 days, so the 2025-12-31 row was used.
- The ITF parser was vectorised and corrected before the ITF step was run. It now skips only lower-case second lines (s/r/v) and keeps space-based first lines with a flag, as the protocol says. No ITF result had been seen before the correction.
- The sb_ident/SkyBoT step was first run with one orbit integration per epoch. It hit the 30-minute background limit before writing output (no results seen), and was rerun with one integration per site and parallel queries. Same queries, same criteria.
- Provenance of the Subaru 2020 frames was first not established (SMOKA unreachable, schedule HTTP 403). After the owner supplied HSCLA credentials, it was read from the CORR frame headers (§5).
- Amendment 2 corrects the protocol's disclosure: Phase 0/EXT and Phase 1 had checked the ITF, but only in the Euclid window around 2023-12-30.
- CFHT 2004 sb_ident timed out on all 4 tries (300 s each). That epoch's designated-object check is SkyBoT-only.

## Failures and limitations
- Unpublished survey catalogues, and observations never submitted to the MPC, cannot be checked.
- The ITF check used geocentric predictions. Topocentric parallax at 43 au is ≤ 0.3″, far below the 30″ widening.
- The identity of the submitter of H200024 is unknown.

## Effect on project status
- `docs/STATUS.md`, P1-574 row: add the ITF tracklet (frozen verdict "possible MPC unlinked observations"; post-hoc 0.10″ from the 2016–2023 orbit). P1-574 stays an **unconfirmed candidate**.
- `docs/OPEN_ISSUES.md`: new R-12 (consequences for external contact and MPC policy: the object appears to be in the MPC's unlinked data under someone else's observations), new Q-12 (identify the H200024 submitter and the Subaru 2020 programme). R-10 gains an observation (see below).
- **Side observation for R-10 [CALC]:** the barycentric osculating semi-major axis implied by the stored state of the Codex 2004–2023 fit (`des/results/cfht/fit-joint/refit.json`) is 42.749 au. This equals the a = 42.749 au stored in `review574/results/r2_orbit.json`. The quoted 43.081 au uses a different convention. This supports the "element convention" explanation, but the convention of the quoted value is still not documented.
