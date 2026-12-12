# P1-574: Euclid-agnostic search for moving objects in the 2020 Subaru corridor — report

- **Study ID:** 2026-12-12-p1574-blind-2020
- **Protocol:** `PROTOCOL.md`, registered at `3ad8594`. Amendment 1 (linking rule, injection bookkeeping) at `02984e8`, made before any real-search output was examined.
- **Catalogue frozen** at `9cef5da`, before the Euclid comparison was run.
- **Run:** 2026-12-12 (UTC).
- **Code:** `code/tiles.py`, `code/search.py` (`fetch`, `tiles`, `link`), `code/compare.py` (`setup`, `run`, `--posthoc`), `code/forced.py` (post hoc).
- **Data:** HSCLA la2020 warps; checksums in `results/MANIFEST.json`. The pixels were deleted after processing. Re-downloads of three tiles were byte-identical.

## Summary

- **[OBS] Data.** All 30 tiles were fetched, including the seven outer tiles that returned HTTP 503 in 2020: 63 r2 150 s warps per tile, about 8.7 GB.
- **[STAT] Completeness is high, but the catalogue is not clean.**
  - Injections were recovered in 20 of 21 eligible cases at r 24.2 and 24 of 26 at r 25.0.
  - The registered thresholds (S/N ≥ 5 per night, joint ≥ 8) let through about as many links in the time-scrambled control as in the real data: 1 297 against 1 276 in the catalogue region.
  - Most false links pair a static residual on one night with noise on another.
- **[CALC] Registered outcome: "not recovered".** No link met the registered criterion of being within 1.0″ of the nearest of 20 conditional draws on every night, with a rate within 0.3″/h. The scrambled control also gives 0.
- **[OBS] P1-574 was nevertheless recovered without using Euclid.**
  - A link on 15 and 17 Oct, at r 24.2/24.5 with joint S/N 51.5, is P1-574. Its 15 Oct tracklet lies within 0.03″ of the archived position after moving it to the same time.
  - Its rate matches the Euclid family to 0.005″/h, but it lies 2.2″ from the nearest draw.
  - The registered criterion failed because 20 draws are too sparse for the conditional spread of several arcseconds. This is a design error in the criterion, not a property of P1-574.
  - The 16 Oct position fell in a gap between tiles (see Limits).
- **[CALC] Post hoc: Mahalanobis criterion.** Using each node's draw covariance plus 0.15″ per axis and χ² ≤ the 0.997 quantile, with the same rate cut:
  - Real: **2 compatible links.** One is P1-574 (χ² 0.01, Δv 0.008″/h, rv −0.00013 AU/d, a ≈ 43 AU). The other is **X** (see below).
  - Scrambled: 2 compatible links. Both come from one static artefact (r ≈ 20.8). So this criterion admits noise at about one source per catalogue.
- **[OBS] X: a faint mover not examined before** (post hoc).
  - Found on 15 and 16 Oct at S/N 12.3 and 10.1, r ≈ 25.2–25.5.
  - It moves at (−2.61, −1.11)″/h, almost the same as P1-574's (−2.73, −1.15). It lies about 600″ along the corridor from P1-574, where the 2020 outer tile returned HTTP 503.
  - Forced stacks on its predicted track:
    - 14 Oct: **S/N 16.8**, r 25.6, empirical p = 0.003 against 300 blanks;
    - 17 Oct: **S/N 0.95**, where about 6–7 would be expected. The best point within ±6″ and ±0.4″/h is S/N 4.6, consistent with noise.
  - The missing 17 Oct signal is unexplained.

## Does X compete with P1-574 as the Euclid source?

On the 2020 astrometry alone, X is compatible with the Euclid family. As T3 of the [backcast study](../2026-12-12-p1574-backcast-2023/REPORT.md) showed, a single 2020 opposition constrains 2023 only weakly. Three points favour P1-574:

1. **Brightness.**
   - Euclid measured VIS 24.2. P1-574 had r 24.2–24.3 in 2020, consistent with that.
   - X has r ≈ 25.5, about 1.2 mag fainter. Its per-night S/N of 10–17 gives σ ≈ 0.1 mag. The distance change between 2020 and 2023 is small at about 43 AU, and the possible variability of P1-574 is about 0.3 mag (Q-13).
2. **Orbit.**
   - A link from X to Euclid requires a radial velocity near the edge of the bound family, rv −0.0022 AU/d, with a ≈ 141 AU and high e.
   - P1-574 sits at rv −0.0001 AU/d, with a ≈ 43 AU.
3. **Other oppositions.** DES 2016/2018, the third-party 2019 tracklet and Subaru 2020 predict the Euclid position to 0.34″ (backcast T1). Nothing comparable exists for X.

**Assessment [HYP].**
- Within this footprint and depth, P1-574 is the only mover consistent with Euclid in astrometry, rate and brightness.
- X is a real-looking faint mover with a similar rate. It is a reminder that the corridor holds more than one object at these rates. Its brightness rules it out as the Euclid source unless the object varied by more than a magnitude.
- This is a post-hoc assessment. The registered test did not produce a valid answer.

## Limits

- **Purity.** The registered S/N thresholds are too low for about 1 300 velocity trials per pixel, so false links dominate the catalogue. A useful catalogue needs a threshold calibrated on the scramble control, set before the next look.
- **Footprint gaps.** HSCLA cutouts are aligned with RA and Dec, but the tile centres follow the tilted track, which leaves gaps.
  - For P1-574-like motion, 95.6–95.8% of the catalogue region is covered on each night, 96.4% on at least 2 nights and 90.7% on all 3.
  - P1-574's 14 and 16 Oct positions fall in gaps.
- **Nights.** 16 and 17 Oct have only 6–7 visits over about 0.9 h, so velocities from those nights are poor.
- **Not blind.** P1-574's 2020 position was known, and the core tiles had been searched before. The outer tiles, including X's, had not.
- **Not run.** The noise model uses a MAD per visit; no variance plane was used. The cached `hscla-cache` warps were not used: all pixels were fetched afresh.
- **SkyBoT (post hoc).** At X's 16 Oct epoch and position, observatory T09, radius 180″, the only object is main-belt asteroid 2015 RQ331, 141″ away and moving at about 30″/h. X has no known counterpart (`results/skybot_X.txt`). MPC has not been checked.

## Files

`results/summary.json` (counts and controls) · `results/links_{real,scramble,inject}.json` (frozen catalogue) ·
`results/injections.json` · `results/euclid_comparison*.json` (registered and post hoc, real and scramble) ·
`results/posthoc_forced.json` (X) · `results/tiles/*.json` (per-tile tracklets) · `results/MANIFEST.json`
