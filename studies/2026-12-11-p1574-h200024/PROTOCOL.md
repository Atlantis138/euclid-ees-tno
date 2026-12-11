# P1-574: the 2019 MPC isolated tracklet H200024 and its pixels — protocol

- **Study ID:** 2026-12-11-p1574-h200024
- **Frozen:** 2026-12-11 (UTC), at the commit that adds this file.
- **Requested by:** the owner, on 2026-12-11: "Can you study the 2019 MPC short tracklet, and the related pixels? The Subaru site may be unreachable (service pause since December), and HSCLA may not have the data, but try first."
- **Questions:**
  1. Is the tracklet internally consistent with one slowly moving object?
  2. How likely is a chance coincidence between an unrelated tracklet from that night and P1-574's prediction?
  3. Can the images behind it be obtained, and do they show P1-574 at the reported positions?

## Already seen (disclose)
- The identity pre-check (`studies/2026-12-11-p1574-identity-precheck/`) found H200024 in the ITF: five g-band observations from T09 on 2019-11-01, 07:18–11:38 UTC. It reported a 9.1″ offset from the frozen 2020–2023 prediction, and post hoc 0.10″ from the 2016–2023 orbit. The five 80-column lines are in its `results/posthoc_tracklet_H200024.json`.
- No other T09 tracklet of that night has been looked at.
- **Pixel availability, checked before this freeze (metadata only, no pixels):**
  - HSCLA `la2020` file tree: night directories near the date map as 02854 → 2019-10-25 and 02867 → 2019-11-07. The directory for 2019-11-01 (about 02861) does not exist, and the neighbouring 02860 and 02863 hold only NB0816 narrow-band data.
  - An HSCLA warp cut-out at the tracklet position (header only) exists in HSC-R. HSC-G, HSC-I and HSC-Z return 404.
  - HSC-SSP PDR3 (`hsc-release.mtk.nao.ac.jp`) answers 401: an account is needed, and the project has none in this environment. SMOKA did not answer.
  - Interpretation, not tested: the 2019-11-01 g-band images are probably HSC-SSP survey data, which HSCLA does not include. The COIAS citizen-science project, which reports from HSC-SSP images, is a candidate submitter (pre-check Q-12).

## Step A: tracklet internal consistency (descriptive)
Fit a linear motion in (RA·cos δ, Dec) against time to the five positions. Report:
- residual RMS and maximum residual;
- rate and PA;
- the magnitude spread, compared with the expected g ≈ 25.2 (r ≈ 24.3, g − r ≈ 0.9 assumed).
These numbers are descriptive.

## Step B: chance-coincidence estimate (test of the pre-check interpretation)
1. Take all T09 records in the ITF with UTC dates in MJD 58788.0–58789.0. Group them by tracklet ID and fit each tracklet as in step A.
2. The motion-matched set M is the tracklets other than H200024 whose rate is within 20 % of, and PA within 20° of, P1-574's predicted motion. That motion comes from the frozen orbit at site T09 and H200024's mean time.
3. For radius R = 1° and 2° around H200024's mean position:
   - n_M is the number of tracklets in M whose mean position lies within R;
   - A_cov is the covered area, i.e. the area of 0.1° × 0.1° cells within R that contain at least one T09 record of that night (any tracklet).
4. Density ρ = max(n_M, 1) / A_cov. Using 1 when n_M = 0 makes this a conservative upper bound.
5. The expected number of chance coincidences is λ = ρ × (area of the frozen 3.44σ ellipse widened by 30″ at H200024's mean time). This is the pre-check's match rule. P(chance) = 1 − exp(−λ).
6. As a descriptive extra, also give λ for a circle of radius 1″. This corresponds to the post-hoc 0.10″ agreement with the 2016–2023 orbit, but it uses no orbit uncertainty, so it is not a test.

**Verdict for B:**
- **"coincidence unlikely"** if P(chance) < 0.01 at both radii;
- **"coincidence not excluded"** if P(chance) ≥ 0.05 at either radius;
- **"inconclusive"** otherwise.

## Step C: pixels
Try the sources in this order: HSCLA `la2020`, HSC-SSP PDR3, SMOKA.
- If no source supplies the 2019-11-01 images, step C is reported as **"pixels not available"**, with each access attempt and its HTTP result. Never report this as "no detection".
- If images are obtained, then before any measurement the exact procedure is appended as an amendment, within these frozen rules:
  - **Positions:** use the five reported ITF positions, plus the prediction of the 2016–2023 orbit at each visit time.
  - **Detection:** forced PSF or aperture photometry at the expected position in each g visit of that night covering it. A detection needs S/N ≥ 4 and a centroid within 1.0″ of the expected position.
  - **Stationary check:** an image of the same sky position from another epoch (another night, any broad band) must show no source above S/N 4 at those positions.
  - **Verdict:** **"pixels confirm a moving source"** if at least 3 visits give detections and the stationary check passes; **"pixels do not confirm"** if the images cover the positions but the rule fails; **"incomplete"** otherwise.

## What this study does not decide
- Whether H200024 should be linked to P1-574 at the MPC, or who holds discovery credit. Those decisions belong to the MPC.
- No MPC submission is made.

## Amendment 1 (2026-12-11, after pixel access was obtained; before any pixel was read)

**Seen so far.**
- Steps A and B are complete (commit 1cf7545).
- The owner then supplied an HSC-SSP PDR account (proxy-injected). The PDR3 file tree has night directory `pdr3_wide/02861/HSC-G`.
- Warp cut-out *headers only* (`nodata=true`) at the H200024 position show six HSC-G visits from tract 9960, all on 2019-11-01, 150 s each. Their DATE-AVG (UTC) times are:
  - 190194 at 06:09:36;
  - 190250 at 07:18:46;
  - 190262 at 07:37:10;
  - 190336 at 09:43:46;
  - 190348 at 10:02:04;
  - 190402 at 11:38:16.
- The five ITF observations match the last five visits in time. Visit 190194 was **not reported** in H200024.
- No other PDR3 band has a warp at this position (R, R2, I, I2, Z, Y all return 404).
- No pixel values have been read.

**Procedure for step C**, fixed here. Code: `code/h200024.py` steps `pixels` and `stationary`.
1. **Cut-outs.** For each of the six visits, a 40″ × 40″ PDR3 warp cut-out (image, mask, variance), `rerun=pdr3_wide`, `filter=HSC-G`, centred on the expected position.
2. **Expected positions.**
   - For the five reported visits: the ITF position of the matching observation, moved to the warp's DATE-AVG with the step-A linear motion.
   - For visit 190194: the step-A linear motion extrapolated to its DATE-AVG, 1.15 h before the first reported point. Also listed: the prediction of the 2016–2023 orbit (`orbit_2016_2023`, site Subaru).
3. **Photometry.**
   - Background: sigma-clipped (3σ) median in an annulus of 3″–5″.
   - Flux: summed in a circular aperture of radius 1.0″.
   - Noise: standard deviation of the fluxes of 300 apertures of the same size placed at random in the cut-out, more than 3″ from the expected position, rejecting those that touch a masked or NaN pixel. This includes correlated noise from resampling.
   - S/N = flux / noise.
4. **Centroid.** Background-subtracted first moment within 1.5″ of the expected position, iterated three times from the expected position. Offset = centroid − expected.
5. **Detection.** S/N ≥ 4 and centroid offset ≤ 1.0″ (frozen values).
6. **Stationary check.** HSCLA `la2020` HSC-R warp cut-outs at the same six sky positions, from every visit not taken on 2019-11-01 (the earlier metadata probe listed a 2019-10-02 r2 visit). Same photometry. The check passes if no position has S/N ≥ 4 in any of those warps. If no such warp can be fetched, the stationary check is "not done" and the step-C verdict is "incomplete".
7. **Same-night empty-sky control (descriptive).** In each g visit, measure the same aperture at the expected positions of the other visits that are at least 3″ away. This shows that the sky there is empty when the object is elsewhere.
8. **Magnitudes (descriptive).** If the warp header gives a zero point (`FLUXMAG0`, or a calibrated-flux unit), convert the flux to an AB magnitude.
9. **Images.** A PNG stamp per visit, with the expected position marked.

**Verdict:** the frozen step-C rule. Visit 190194 is reported separately as an out-of-sample check: the tracklet's submitter did not report it, so a detection there at the extrapolated position is independent of the ITF positions.
