# P1-574: the 2019 MPC isolated tracklet H200024 — report

- **Study ID:** 2026-12-11-p1574-h200024
- **Protocol:** `PROTOCOL.md`, frozen at fc37c59. No amendments.
- **Run:** 2026-12-11 (UTC). Code: `code/h200024.py`. Inputs: `results/MANIFEST.json`.
- **Status:** steps A and B are complete. Step C (pixels) is **not complete**: the images have not been obtained yet.

## Summary

- **[CALC]** H200024 behaves like one object in uniform motion. The five positions over 4.3 h fit a straight line with 0.09″ RMS, and its motion is 2.59″/h at PA 247.2°. The prediction for P1-574 is 2.57″/h at PA 247.0°.
- **[STAT]** A chance coincidence is very unlikely: P(chance) ≈ 3 × 10⁻⁴ under the frozen rule. The verdict is **"coincidence unlikely"**.
  - The ITF holds 4539 T09 tracklets from that night.
  - Within 2° of H200024, only 3 other tracklets move like P1-574 (rate within 20 %, direction within 20°), and none of them lies within 1°.
- **[OBS]** The images have not been obtained:
  - HSCLA has no broad-band data from that night.
  - HSC-SSP PDR3 needs an account.
  - SMOKA does not answer.

## Step A: the tracklet itself (`results/tracklet.json`)

| Quantity | Value |
|---|---|
| Observations | 5, 2019-11-01 07:18–11:38 UTC (span 4.3 h) |
| Linear-motion fit residuals | RMS 0.09″, max 0.13″ |
| Measured motion | 2.59″/h at PA 247.2° |
| Predicted motion (frozen orbit, T09) | 2.57″/h at PA 247.0° |
| Magnitudes (g, as reported) | 24.8, 25.0, 25.4, 24.4, 25.1. Mean 24.9, s.d. 0.37 |
| Expected g | about 25.2 (r ≈ 24.3, g − r ≈ 0.9 assumed) |

The residuals match good HSC astrometry, and the brightness matches P1-574 within the uncertainties. The magnitude spread of 0.37 mag is what you expect for an object near the detection limit.

## Step B: chance coincidence (`results/chance.json`)

That night, T09 reported:
- 17 546 ITF records in 4539 tracklets, all with `H` IDs;
- 177 of them slower than 5″/h, that is, distant objects;
- records at RA 350°–20° and 30°–40°, at Dec −6° to +4.7° (most between +3° and +4.7°).

H200024 lies near the northern edge of the night's coverage.

| Radius | Other tracklets | Motion-matched | Covered area | Density used | λ (frozen ellipse) | P(chance) |
|---|---|---|---|---|---|---|
| 1° | 280 | 0 (1 used, conservative) | 1.98 deg² | 0.51 deg⁻² | 2.6 × 10⁻⁴ | 2.6 × 10⁻⁴ |
| 2° | 922 | 3 | 5.75 deg² | 0.52 deg⁻² | 2.6 × 10⁻⁴ | 2.6 × 10⁻⁴ |

The frozen 3.44σ ellipse, widened by 30″, has semi-axes of 31″ × 67″ (area 5.1 × 10⁻⁴ deg²). The three motion-matched tracklets within 2° are:
- H241170 (2.96″/h, PA 241.8°);
- H301796 (2.51″/h, PA 246.4°);
- H451960 (2.37″/h, PA 247.0°).

They lie 0.8°–2° away, so they are other distant objects in the same fields.

Descriptive extras, not part of the verdict:
- Without the motion requirement, using every tracklet, λ would be 0.07–0.08. The motion match is what makes the coincidence improbable.
- For a 1″ circle, the scale of the post-hoc 0.10″ agreement with the 2016–2023 orbit, λ ≈ 1 × 10⁻⁷. That number uses no orbit uncertainty, so it is not a test.

**Verdict B: coincidence unlikely.** P(chance) < 0.01 at both radii.

## Step C: pixels (`results/pixel_access.json`)

| Source | Result |
|---|---|
| HSCLA `la2020` file tree | Nights around the date are present (2019-10-25 to 10-29, 11-07, 11-08). The 2019-11-01 night has no directory; the neighbouring directories hold only NB0816 narrow-band data. |
| HSCLA warp cut-out at the position | Only HSC-R exists (one r2 visit, 2019-10-02). HSC-G, HSC-I and HSC-Z return 404. |
| HSC-SSP PDR3 | HTTP 401: an account is needed (free registration, non-commercial scientific or educational use). |
| SMOKA | No response. |

**[HYP]** The 2019-11-01 g-band images are probably HSC-SSP Wide survey data. HSCLA leaves out SSP data, which are released through the SSP public data releases instead. Two things support this:
- all of the night's T09 tracklets carry `H` IDs and cover the SSP fall equatorial region;
- the COIAS citizen-science project reports moving objects from HSC-SSP images.

**Step C status: pixels not available (so far).** This is not a non-detection.

## What this means

- **[HYP]** H200024 is very probably P1-574. It is consistent with one moving object, and its motion matches the prediction closely. A chance coincidence with an unrelated tracklet from that night has probability ≈ 3 × 10⁻⁴.
- The tracklet was measured by someone else from images this project never analysed, so it is independent evidence for the object.
- It does not yet confirm the pixels. That needs the HSC-SSP images (step C).

## Limits

- The density estimate uses ITF tracklets only. Tracklets that were linked to designated objects have left the ITF, so the true density of slow movers is a little higher. The conservative floor at 1° (counting 1 when the count is 0) partly covers this, and the 2° count already includes 3. Even a density ten times higher would give P(chance) ≈ 3 × 10⁻³.
- The coverage area is a cell-count proxy (0.1° cells containing at least one record). It tends to underestimate the area where few objects were found, and that inflates the density, which is the conservative direction.
