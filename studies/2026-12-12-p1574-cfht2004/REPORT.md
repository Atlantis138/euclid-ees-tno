# P1-574 • testing the CFHT 2004 association

[STAT] **Insufficient evidence under the fixed rule.** Including one provisional 2010 normal point improves conditional precision yet moves the 2004 prediction away from the archived peaks. A southwest displacement inferred from September 12 transfers to the other two nights. This is a post-hoc clue. Two additional July bands fail the independent flux gate. Keep both CFHT epochs outside the adopted 2016–2023 fit.

## Time and dynamics

[OBS] [Timing and fits](results/timing-and-fits.txt). DATE-OBS contains the date alone. Reading UTC-OBS separately and adding half EXPTIME reproduces all five 2010 and six 2004 r CADC midpoints within 0.009 s. Start times agree with MJD-OBS within 0.009 s. The date-only WCS warning does not imply a shift in the times used. The two July additions agree within 0.002 s.

[CALC] Average the four usable Gaia centroids relative to the adopted trajectory and restore its position at mean UTC 2010-11-05 05:30:17.156. The normal point (357.69220307°, −0.67046846°) is (+0.156, −0.035) arcsec from prediction. The per-axis random term is 0.0375″. A shared 0.12″ floor gives 0.126″ total. This floor is an assumption, with sensitivity checks below. The same-night point contributes two coordinates. It carries no independent rate measurement. The pixels were selected around the prediction, limiting independence.

[CALC] The archived 2016–2023 solution has χ² 16.483/34. The comparison fit has 16.829/36, Δχ² 0.346 below 9.21. The semimajor axis changes from 43.07665 to 43.07640 AU, e from 0.037704 to 0.037691. No 2004, 2017 CFHT or 2019 ITF data enter either fit. [States projected at exposure midpoints](results/orbits.json).

## Fixed-position experiment

[OBS] All six r images passed Gaia checks with 17–26 stars and median leave-one-out errors of 0.036–0.083″. Legacy photometry used 12–19 stars. The adopted September 12 prediction moves east 0.328″ and north 0.071″ with the primary extension. The three archived astrometric positions then lie 0.77–0.98″ from prediction, versus 0.51–0.71″ originally. These separations are correlated.

| Orbit | Sep 12 major 1σ (″) | Jul 14 S/N | Sep 12 S/N | Sep 14 S/N | Joint | Upper rank |
|---|---:|---:|---:|---:|---:|---:|
| Adopted | 1.68 | 0.91 | 5.72 | 0.98 | 5.44 | 5.10% |
| 2010 floor 0.12″ | 0.54 | 0.48 | 3.06 | −0.05 | 2.68 | 10.39% |
| 0.06″ | 0.47 | 0.47 | 3.03 | −0.04 | 2.65 | 10.34% |
| 0.25″ | 0.75 | 0.50 | 3.28 | −0.08 | 2.85 | 9.45% |

[STAT] Joint ≥7, two nights ≥3 and rank <1% all fail. Ranks use 2,000 complete translated tracks plus one. Fixed positions sample only the centers of uncertain predictions. This cannot exclude a displaced source. The earlier review's p ≈ 0.08 tested a different statistic.

![Fixed predictions and deep r images](results/fields.png)

## A1 • cross-night diagnostic after inspection

[CALC] After seeing all images, use only September 12 to estimate one shift via a positive squared S/N centroid within 1.8″. This gives (−0.651, −0.388)″ or 0.76″ southwest. Its conditional Mahalanobis distance is 1.41–1.60 across the nights, or 1.16–1.32 with a 0.25″ floor. These distances describe geometry only.

[OBS] At this shift July 14 gives 3.51, September 14 gives 4.47. September 12 visits give 4.71, 3.83, 5.37 and 4.03 along a predicted 5.82″ path. At the stationary mean position they give −1.29, 2.04, 1.57 and −0.29. The latter is a single stationary alternative. Deep DR10 r S/N ranges from −1.89 to +2.81. The last Sep 12 visit may contain background flux. July r ≈24.83 is fainter than September (roughly 23.7–24.0) and its patch is asymmetric. A blend or flux loss remains possible.

![Transfer of the September 12 offset](results/transfer.png)

[STAT] Repeating the entire transfer on each translated track gives 1/2,000 controls with both other nights at least as strong by the minimum statistic (plus-one rank 0.10%). One zero-weight control retained zero offset. In contrast 116/2,000 equal or exceed the six-frame sum (10.59, plus-one rank 5.85%). Field sources and overlapping translations matter. The minimum statistic rewards consistency and was selected after inspection. Neither rank is a global false-association probability.

## A2 • additional July exposures

[OBS] [July results](results/july.txt). Fixed A1 shift before fetching g and z. Both have 18 Gaia stars. Visit 754246p (z) gives 1.66 and 754248p (g) gives 2.09. Later DR10 gives −0.12 and 1.12, respectively. [CALC] At the July r estimate and assumed colors, expected S/N is 1.11 and 2.49. At r=24.36 it is 1.71 and 3.85. [STAT] Combined 2.65 with rank 4.55% misses both thresholds (3 and 1%). Limited sensitivity and same-night dependence prevent a strong conclusion.

## Reproduction

[Protocol](PROTOCOL.md), original registration 5d1536f, amendments 4fa83e4 and 0baaf25. Use Python 3.12, NumPy 2.3.5, SciPy 1.17, Astropy 8.0.3, SEP 1.4.1, Matplotlib 3.10.8 and jplephem. From this directory, with default scratch paths, first ensure the prior 2010 validation cache exists (run its code/get.py in that study if needed). Run

    python code/get.py
    python code/compare.py
    python code/pixels.py
    python code/pixels.py --july

The 2019 refit helper copies the archived code to /tmp/check04/dynamics. Use a fresh scratch directory for clean reproduction. Inputs are recorded in [manifest](results/manifest.json), [July manifest](results/july-manifest.json) and the previous validation log. [Pixel log](results/pixels.txt) includes all visits, ranks and controls. The timing log omits archived program chatter about its own older preliminary fit. No changes to the archived data or official orbit.
