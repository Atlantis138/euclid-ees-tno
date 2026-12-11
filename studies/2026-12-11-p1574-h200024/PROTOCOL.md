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
