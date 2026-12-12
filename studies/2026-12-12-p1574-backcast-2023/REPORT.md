# P1-574: predicting the 2023 Euclid positions without Euclid — report

- **Study ID:** 2026-12-12-p1574-backcast-2023
- **Protocol:** `PROTOCOL.md`, registered at `e53de00` before any Euclid-free fit was run. No amendments.
- **Run:** 2026-12-12 (UTC). Code: `code/backcast.py` (`setup`, then `run`). Results: `results/backcast.json`.
- **Label:** exploratory. The Euclid positions are the discovery data, and the earlier epochs were found near Euclid-based predictions (see Limits).

## Summary

- **[CALC] R0 passed.** With the Euclid term included, the code reproduces solution B: Δχ² = 9 × 10⁻¹⁰, Δa = 7 × 10⁻¹² AU.
- **[CALC] T1 (DES 2016/2018 + 2019 + Subaru 2020, no 2023 data): consistent.**
  - The prediction for the mean Euclid position is off by 0.34″ (E −0.32″, N −0.12″). The prediction's 1σ ellipse is 0.54″ × 0.11″, so the offset is 0.66σ.
  - χ²_pred = 14.8 for 22 coordinates, against a threshold of 40.29.
  - The predicted rate differs from the measured rate by about 0.002″/h, about 1% of the 0.198″/h motion.
  - Fitting these epochs alone gives a = 43.078 AU, e = 0.0379 (B: 43.080, 0.0377).
  - Chance-alignment scale: 7 deg⁻² × the 3σ ellipse area ≈ **9 × 10⁻⁷**.
- **[CALC] T2 (2019 + Subaru 2020 only): consistent, and informative across the track.**
  - The prediction ellipse is 966″ along the track and **0.31″ across it**.
  - Euclid lies 272″ along the track (0.28σ) and **0.18″ across it**.
  - χ²_pred = 14.9; rate difference about 0.01″/h.
  - Chance-alignment scale ≈ 5 × 10⁻³ (the area is set by the long axis).
- **[CALC] T3 (Subaru 2020 alone, 4 nights over 3 days): no constraint.**
  - Across the 658 bound radial-velocity nodes, the predicted mean position lies 1.5–2.9° from Euclid, with 1σ of 5.2–6.5°.
  - The grid's 171 "passing" nodes reflect the huge uncertainty, not agreement. The linear covariance is not valid at these scales.
- **[CALC] T4 (2019 alone, 5 positions over 4.3 h): no constraint.**
  - Only 169 of 801 nodes are bound; one node failed to fit.
  - The predicted mean position lies 1–9° from Euclid, with nominal 1σ of 190–560°.
  - The covariance is numerically degenerate, so even χ²_pred is negative. The 20 "passing" nodes are meaningless.

## What this answers

The question was whether the 2023 Euclid short arc, extended backwards, could have been linked to a different object.

- **Subaru 2020 or the 2019 tracklet alone cannot answer it** (T3, T4). One opposition does not determine an orbit well enough to reach back to, or forward to, a point three years away.
- **Two or more oppositions do answer it.** 2019 + 2020 confine the 2023 position to a line 0.3″ wide, and Euclid falls on it. Adding DES confines it to an ellipse about 0.5″ × 0.1″, and Euclid falls inside.
- If the 2016–2020 detections belonged to some other object, its orbit would have to pass through the Euclid position and rate at the 0.3″ and 1% level. An unrelated TNO at this density does so with a probability of order 10⁻⁶ (scale only; no trial factor defined).

## Limits

- **Not a blind test.**
  - The Euclid positions were inspected long before this study.
  - Subaru 2020 was found by searching a corridor predicted from Euclid.
  - DES 2016/2018 and the 2019 tracklet were located or checked near predictions from orbits that included Euclid.

  A wrong 2020 match combined with early epochs selected around a Euclid-based orbit could, in principle, reproduce some consistency. That would need the DES and 2019 sources to be real detections of the 2020 object, or noise that happens to line up with it. The pixel checks in the DES and 2019 studies argue against noise, but this study does not test them.
- DECam 2023 is excluded from both sides. CFHT is not used.
- The chance-alignment scale uses the survey density to VIS 25, without a magnitude or rate cut. It is an order of magnitude, not a probability.
- The archived error model is kept unchanged.
