# P1-574: Euclid-agnostic search for moving objects in the 2020 Subaru corridor — protocol

Study ID and registration time (UTC) · 2026-12-12-p1574-blind-2020, registered in the commit that adds this file.

## Question and scope

The 2020 Subaru recovery searched the corridor predicted by the 2023 Euclid arc, using only velocities on
that orbit family. A different moving object in the same corridor could, in principle, have been linked to
Euclid. Earlier studies did not catalogue the other movers.

This study searches the whole corridor without using Euclid in the detection step. It asks:

1. How many moving sources at TNO-like rates are present?
2. Which of them are compatible with the Euclid bound-orbit family?

If P1-574 is the only compatible mover, the 2020↔2023 link is unique within this footprint and depth. If another
compatible mover exists, the linkage becomes ambiguous and goes to the owner.

Outside scope: orbit changes, other years, MPC status, new photometry.

## Inputs and independence

- HSCLA la2020 HSC-R warps (image + mask) for 2020-10-14…18, fetched afresh over 30 tiles (`config/tiles.csv`, from
  `code/tiles.py`). This covers the gross corridor of the original search plus a 150″ along-track motion buffer, including
  the seven outer tiles that returned HTTP 503 in 2020. Pixels are processed tile by tile and then deleted. Checksums go to
  `results/MANIFEST.json`.
- **Prior exposure:** the 2020 pixels of the core tiles were searched and inspected before. P1-574's 2020 position is known to the
  analyst. The outer tiles have never been examined. The detection code does not read Euclid data, the orbit or P1-574's position.
  The corridor geometry does use the Euclid family, by design.
- Seeing per visit: the archived estimate (`visits.csv`) where available.

## Method

- Selection: r2, 150 s, seeing ≤ 1.2″. Images scaled to zero point 27, PSF-matched to 1.2″ with a Gaussian kernel.
- Difference images: for each search night (15, 16, 17 Oct), the template is the per-pixel median of the visits on all other
  nights (14–18 Oct), with at least 4 visits.
- Matched filter: Gaussian PSF flux estimate. The noise of each visit is the MAD of its filtered flux map.
- Shift-and-stack within each night, with integer pixel shifts about the night's mean epoch. The generic velocity grid is
  vE −6…+2″/h and vN −3…+3″/h, in steps of 0.2″/h. S/N = Σwf / √Σw with w = 1/σ², and at least 3 visits.
- Tracklets: per pixel, the maximum S/N over velocities. Keep local maxima with S/N ≥ 5, using non-maximum suppression within 2″.
- Linking across nights (no Euclid input):
  - pairs with |Δv| ≤ 0.5″/h and a mean-velocity position prediction within 6″;
  - mean speed ≥ 0.5″/h;
  - S/N ≥ 5 on each linked night and joint S/N ≥ 8;
  - at least 2 nights;
  - a 3-night chain supersedes its pairs.
- Catalogue region: the position at 2020-10-16 11:00 UTC lies within 125″ of the corridor centreline, and within its along-track range extended by 120″.
- Controls, run in the same pass:
  - **scramble:** visit times permuted within each night (seed 2020). This gives the false-link rate.
  - **inject:** 4 moving Gaussian sources per tile at VIS-like r 24.2 and 25.0, with velocities uniform over the grid (seed 574). This gives completeness.
- **Freeze:** commit the linked mover catalogue and the control outcomes before the Euclid comparison is run.
- Euclid comparison (after freeze):
  - Recompute the Euclid DET + DECam bound-orbit profile with the archived `orbit.py`, with 20 conditional draws per node.
  - A mover is **compatible** if at some bound node, on every detected night, its position is within 1.0″ of the nearest draw and its rate is within 0.3″/h.

## Evaluation

| Outcome | Criterion | Interpretation |
|---|---|---|
| Unique | Exactly one compatible mover | The 2020↔2023 link is unique in this footprint at this depth |
| Ambiguous | ≥ 2 compatible movers | Report all of them; the owner decides on the linkage |
| Not recovered | No compatible mover | The search failed to recover P1-574; report and diagnose, with no change to the linkage |
| Control validity | Scramble: report the false links. Injection: report recovery at r 24.2 and 25.0 | If completeness at r 24.2 is below 80%, the uniqueness result is weak |

Missing tiles (HTTP errors after 4 retries) are reported as uncovered area. They are not counted as empty.
Stopping rule: one run. Any change goes in an amendment and is labelled post hoc.

## Amendments

### Amendment 1 — 2026-12-12 (before any real-search output was examined)

**Prior exposure.** One end tile (`b00s`, about 1000″ from P1-574's 2020 position) was processed in a scratch directory to test the code.
Only tracklet counts, noise levels and the injected sources were examined. No real tracklet was inspected, and no linking was run.

**Changes.**
1. *Linking.* The nights of 16 and 17 Oct span only 0.95 h and 0.90 h, so their tracklet velocities are uncertain to about
   1.2″/0.9 h ≈ 1.3″/h. The registered rule extrapolated tracklet velocities over 24 h within 6″, which would reject true
   movers (an injected r 25.0 source was recovered at a velocity 0.4″/h off). New rule:
   - Positional velocity v_pos = Δposition/Δt between nights.
   - A pair links if |v_pos − v_tracklet| ≤ max(0.5, 1.2/span_h) ″/h for both tracklets, where span_h is that night's visit span.
   - A 3-night chain additionally needs the middle-night position within 3″ of the line through the outer two.
   - S/N and speed cuts are unchanged. The scramble control measures the false-link rate under the new rule.
2. *Injection bookkeeping.* Injections are placed in a single tile, so on other nights they can move out of the tile or onto masked pixels.
   - For each night, record the number of visits in which the injected centre falls on a valid pixel.
   - A fake is eligible if at least 2 nights have at least 3 such visits.
   - It is recovered if a link contains tracklets within 1.5″ of it on at least 2 nights. The velocity condition is replaced by the link rule above.

**Effect on independence.** These changes were prompted by the code test on injections and on the visit timing. They precede any inspection of real candidates.
