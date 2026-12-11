# P1-574: the 2019 MPC isolated tracklet H200024 — report

- **Study ID:** 2026-12-11-p1574-h200024
- **Protocol:** `PROTOCOL.md`, frozen at fc37c59. Amendment 1 (pixel procedure, 2dabc15) was committed before any pixel was read.
- **Run:** 2026-12-11 (UTC). Code: `code/h200024.py`. Inputs: `results/MANIFEST.json`.
- **Status:** complete.

## Summary

- **[CALC]** H200024 behaves like one object in uniform motion. The five positions over 4.3 h fit a straight line with 0.09″ RMS. Its motion is 2.59″/h at PA 247.2°; the prediction for P1-574 is 2.57″/h at PA 247.0°.
- **[STAT]** A chance coincidence is very unlikely: P(chance) ≈ 3 × 10⁻⁴ (step B verdict: **"coincidence unlikely"**). Only 3 of the 922 other T09 tracklets of that night within 2° move like P1-574.
- **[OBS]** **The pixels confirm a moving source** (step C verdict).
  - The images are HSC-SSP survey data, in PDR3 (`pdr3_wide`, tract 9960). Six g-band visits of 150 s each from 2019-11-01 cover the positions.
  - A source is detected at the expected position in **all six**: S/N 4.2–6.1, centroid within 0.28″, aperture magnitudes g ≈ 25.0–25.4.
  - Visit 190194 (06:09 UTC) was **not reported** in H200024. It still shows the source (S/N 5.0) 0.19″ from the position extrapolated from the tracklet. The 2016–2023 orbit predicts that position to within 0.12″.
  - At the same sky positions on 2019-10-02, 21–22 HSCLA r-band visits show nothing. The single largest S/N is 2.2, and the combined S/N is below 3 at every position, down to r ≈ 26.0 (5σ). So this is not a static source.
- **[HYP]** H200024 is P1-574, seen in HSC-SSP images that this project had never analysed.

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

## Step C: pixels

### Access (`results/pixel_access.json`)
| Source | Result |
|---|---|
| HSCLA `la2020` | The 2019-11-01 night has no broad-band data: only NB0816 in the neighbouring night directories. HSCLA excludes HSC-SSP data. |
| **HSC-SSP PDR3** | 401 without an account. With the owner's account (proxy-injected, not stored), the night directory `pdr3_wide/02861/HSC-G` and six warps at the position are available. |
| SMOKA | No response. |

### Measurements on 2019-11-01 (`results/pixels.json`, `results/stamp_*.png`, `results/montage_2019-11-01.png`)
Procedure as in Amendment 1:
- 1.0″-radius aperture;
- background from a 3″–5″ annulus;
- noise from 300 random apertures in the same warp;
- first-moment centroid;
- zero point from `FLUXMAG0` (27.0 AB).

| Visit | UTC (mid) | In ITF | S/N | Centroid offset | g (1″ aperture) | ITF g | Detected |
|---|---|---|---|---|---|---|---|
| 190194 | 06:09:36 | **no** | 4.97 | 0.19″ | 25.07 | — | yes |
| 190250 | 07:18:46 | yes | 5.72 | 0.01″ | 25.20 | 24.8 | yes |
| 190262 | 07:37:10 | yes | 4.19 | 0.09″ | 25.37 | 25.0 | yes |
| 190336 | 09:43:46 | yes | 4.31 | 0.07″ | 25.37 | 25.4 | yes |
| 190348 | 10:02:04 | yes | 5.97 | 0.28″ | 25.14 | 24.4 | yes |
| 190402 | 11:38:16 | yes | 6.11 | 0.10″ | 25.02 | 25.1 | yes |

- The combined S/N of the six detections is about 13.
- **Same-night empty-sky control:** in each visit, the expected positions of the other visits (where the object is not at that time) give |S/N| ≤ 2.9.
- **Montage:** the source moves from east to west, slightly south, through the six frames, as the tracklet motion predicts. Visit 190262 has a horizontal detector artifact below the source position, not on it.
- **Out-of-sample visit 190194:**
  - Its expected position was extrapolated 1.15 h before the first reported point, from the tracklet alone.
  - The source is there at S/N 5.0.
  - The 2016–2023 orbit, which was fitted without any 2019 data, predicts all six visit positions to within 0.22″ of the expected positions.

### Stationary check (`results/stationary.json`)
- The HSCLA `la2020` warps at the six positions come only in HSC-R: 37 visits, all from 2019-10-02, 60 s each. HSC-G, I, Z and Y return 404. Each position falls on valid pixels in 20–22 of these warps.
- The highest single S/N at any position is **2.2**, so the check **passed**.
- Descriptive: the inverse-variance combination per position gives S/N −0.55 to 2.88, with a combined 5σ limit of r ≈ 26.0 (single visit ≈ 24.45). A static source as bright as the g ≈ 25.2 detections (r ≈ 24.3–25 for any plausible colour) would appear at S/N ≈ 15–30 in the combination.

**Step C verdict: pixels confirm a moving source.** All six visits pass the detection rule (at least 3 were needed), and the stationary check passed.

### Deviation
The first `stationary` run labelled the check "failed". That was a code error: apertures that fall off a warp's valid pixels give S/N = NaN, and `NaN < 4` is False. The fix treats NaN as "not covered", not as a measurement. The rule itself is unchanged. The fix is in the code, together with the number of valid warps per position.

## What this means

- The 2019 tracklet is a real moving source in the HSC-SSP g images. It is not a static object or an artifact.
- Its motion and positions match P1-574's predictions. A sixth, unreported visit fits as well.
- Chance coincidence with an unrelated moving object is very unlikely, so H200024 is P1-574 **[HYP, strongly supported]**.
- This gives P1-574 a 2019 epoch measured by others, from survey data this project never used. It is independent support for the object and for the 2016–2023 linkage.
- The submitter of H200024 is still not identified. The images being HSC-SSP survey data fits the COIAS citizen-science project, which reports from HSC-SSP images, but this is not verified.
- Discovery credit and MPC linking are decided by the MPC. This study submits nothing.

## Limits

- The density estimate uses ITF tracklets only. Tracklets that were linked to designated objects have left the ITF, so the true density of slow movers is a little higher. The conservative floor at 1° (counting 1 when the count is 0) partly covers this, and the 2° count already includes 3. Even a density ten times higher would give P(chance) ≈ 3 × 10⁻³.
- The coverage area is a cell-count proxy (0.1° cells containing at least one record). It tends to underestimate the area where few objects were found, and that inflates the density, which is the conservative direction.

- The centroid starts at the expected position. At S/N 4–6 the offsets therefore partly reflect where the search began; S/N is the main test.
- Aperture magnitudes from a 1″ radius are not total magnitudes and are given only for comparison.
- The other-epoch check uses r band, because no other g epoch exists at this position.
