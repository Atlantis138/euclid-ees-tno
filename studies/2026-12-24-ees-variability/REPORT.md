# Short-timescale variability of 532 trans-Neptunian candidates in the Euclid Ecliptic Survey

[中文版](REPORT_zh.md) · [P1-417](P1-417.md) · [Protocol](protocol.md) · [Decision log](changes.md) · [Files and commands](README.md)

**Question and main finding.** Do these faint candidates change brightness within hours by more than the measurement errors?
As a group they do, by about 11 % rms. 173 objects are individually inconsistent with constant flux and 92 of them pass every check.
P1-417 faded, but a drop to one fifth is not established. No rotation period or contact binary is claimed.

**Type of work.** Forced photometry with a protocol frozen locally before the main sample was measured, plus labelled exploratory additions.
The freeze is a local record, not a public registration. The study uses the exposures in which the objects were discovered,
so it is an independent reduction and **not independent observations**.

## Results at a glance

1. **[STAT] The sample varies.** For the 428 batch A objects, the mean of min(z², 16) between visits 3–5 h apart is 3.53, against 0.96 for constant sources injected into the same exposures. The excess is 2.57 (95 % interval 2.22–2.94). None of 10,000 constant catalogues reaches it.
2. **[STAT] 173 objects reject constant flux** at a false discovery rate of 5 %: 169 of 428 in batch A and 4 of 101 in batch B. Of these, 92 pass all six robustness checks, 78 need review and 3 are contaminated.
3. **[STAT] P1-417 faded by an uncertain amount.** The late flux is 0.28 of the reference, 95 % interval 0–0.55. Constant flux is excluded. One fifth, one half and complete disappearance all remain possible.
4. **The time span is short.** The median is 15 h with 5 visits, too little for unique rotation periods.

## Data and method

- **Images.** Public Euclid DR1 VIS frames, one strip of 2048 × 401 pixels per object and exposure, 9,094 in total. Sources are listed in [MANIFEST.json](results/MANIFEST.json).
- **Sample.** 532 Phase 1 tracks in two input lists, batch A (430) and batch B (102). Thirty of them were rejected in Phase 1 and later restored to the lists. Two pilot objects used for development and P1-417 are kept out of the statistics, which leaves 428 and 101.
- **Position.** A five-parameter motion fit to the supplied positions predicts every exposure, including those without a supplied position. The position is then fixed. The measurement does not follow peaks.
- **Flux.** PSF photometry with a model built from 7,071 star images. The static sky under the object is estimated from the other visits. Fluxes are signed and may be negative.
- **Errors.** Constant sources of the same brightness are injected on parallel empty tracks in the same exposures and pass through centroiding, motion fit and photometry. Null distributions come from these injections, not from a formula.

**Coverage.** All 9,329 object–exposure combinations have one status: 8,056 accepted, 770 with a masked core, 148 too close to a quadrant edge,
346 outside the image and 9 rejected by other quality rules. Of the accepted exposures, 822 had no supplied position.

### Controls

| Check | Result | Required | |
|---|---|---|---|
| 4,380 empty tracks in 365 holdout fields | error width 1.006 of nominal, 0.012 % beyond 4σ | 0.90–1.10, < 0.1 % | pass |
| Constant injections at VIS 24.8 / 25.6 / 26.2 | recovered flux 1.0005 / 1.0015 / 1.0035 | within 2 % | pass |
| False alarms of constant injections | 3.1–5.2 % at p < 0.05, 0.6–1.2 % at p < 0.01 | ≤ 6.5 %, ≤ 1.5 % | pass |
| 1,120 real field stars | width 0.90–1.00 at VIS 23.5–25.5, 1.14 at 25.5–26.2 | ≤ 1.15 | pass (evaluated before the freeze) |

![Control experiments](figures/fig1_controls.png)

*Figure 1. Left and centre: injections in holdout fields. Right: real stars.*

## The group varies

![Population test](figures/fig2_population.png)

*Figure 2. Left: excess in each time window, with the number of objects. Centre: other samples and choices. Right: physical size. All values are observed minus constant injections. The row marked \* was added after the results were seen.*

| Batch A unless stated, 3–5 h | Excess (95 % interval) |
|---|---|
| Primary test | 2.57 (2.22–2.94) |
| Without the top 1 % of objects | 2.42 (2.10–2.76) |
| Only visits with at least 2 exposures | 2.77 (2.40–3.16) |
| Both visits detected by the original search | 2.65 (2.27–3.05) |
| At the position found in the image (exploratory) | 2.57 (2.22–2.94) |
| Batch B | 0.51 (0.17–0.92) |

- **Not a few objects.** The ten strongest contribute 14 % of the excess. It is present on every date, in every sky block, near and far from edges, and with or without masked pixels.
- **Not photometric error.** Errors would also appear between consecutive exposures. The excess is near zero at 18 min and reaches its full size after 1–3 h. Constant injections and 497 field stars show none at any separation (exploratory).
- **Not position error.** Every visit was measured again at the position found in the image, with injections treated the same way. The result did not change. In 2,838 visits with a supplied position the median offset is 7 mas and 99 % are below 33 mas. In 102 visits without one the median is 27 mas, 11 exceed 50 mas, and offsets are about 1.5 times the quoted errors (exploratory).
- **Little effect of the original search.** Applying its detection conditions to constant simulations shifts the statistic by at most 0.01.
- **Batch B is weaker,** about 7 % rms against 12 % for batch A objects of the same brightness. It is fainter and was assembled differently, so this study cannot say whether the difference is physical.

![Variation against time between exposures](figures/fig5_structure.png)

*Figure 3. Brightness differences between single exposures against the time between them (exploratory).*

## Individual objects

![Examples](figures/fig7_examples.png)

*Figure 4. Five strong cases and one rejected false signal (lower right), chosen for illustration.*

| | Batch A | Batch B |
|---|---|---|
| Tested | 428 | 101 |
| Corrected p < 0.05 (Benjamini–Hochberg) | 169 | 4 |
| — pass all six checks | 89 | 3 |
| — need review | 77 | 1 |
| — contaminated | 3 | 0 |
| Stricter correction (Benjamini–Yekutieli) | 109 | 2 |

The six checks are: a track fitted without the visit concerned, aperture photometry, removal of the most deviant exposure, static residuals, a constant-velocity track, and image inspection.
Most "needs review" objects are faint and lose p < 0.01 when one exposure is removed. That does not make them false.
An object that is not selected is not shown to be constant.

- **P1-566 is a false signal.** Its last visit had no supplied position and the prediction was off by 0.12″, so the flux came out too low. At the position found in the image it returns from 0.045 to 0.139 µJy.
- **P1-088 and P1-103** are affected by residuals of static sources.
- **After recentring,** all 92 robust objects stay below p = 0.01. Fifteen objects under review rise to p = 0.01–0.05.
- **Size.** The median range between the bright and faint state is 0.28 mag. Only P1-215 and P1-352 have a 95 % lower limit above 0.5 mag, and none above 1 mag.

![All tested objects](figures/fig3_objects.png)

*Figure 5. Left: p-value of every object; the floor of 1 × 10⁻⁵ is set by the number of simulations. Right: range between bright and faint visits.*

Tables: [all 532 objects](results/targets.csv), [173 selected objects](results/candidates.csv), [one evidence page per selected object](figures/evidence/).

## Range and repeat time (exploratory)

A hierarchical fit separates small variation from low sensitivity. It returns zero for constant injections and recovers two simulated populations.

| Range above | Share of batch A (95 % interval) |
|---|---|
| 0.2 mag | 49 % (41–56 %) |
| 0.3 mag | 30 % (23–38 %) |
| 0.5 mag | 10 % (6–13 %) |
| 0.75 mag | 3 % (2–5 %) |
| 1.0 mag | below 0.6 % |

These shares assume sinusoidal curves, so narrow minima are underestimated. The median photometric repeat time is 7.6 h (6.4–10.3 h), dominated by strong variables.
With two maxima per turn the rotation period would be about 15 h, which the data cannot test.
Twelve objects allow a single interval of repeat times under one sinusoid, for example P1-267 (4.15–4.28 h) and P1-453 (10.7–12.2 h). [HYP] These are not rotation periods: the fits of P1-177, P1-267 and P1-364 leave residuals (p about 0.01–0.02) that point to other shapes.

## What is missed

![Recovery](figures/fig4_completeness.png)

*Figure 6. Recovery from simulated errors at the strictest corrected threshold, a conservative choice.*

- **Brightness.** An 8 h, 0.6 mag sinusoid is found in 96 % of objects brighter than VIS 25 and 26 % of those fainter than 26.
- **Shape.** At 8 h and 1.0 mag: single drop 93 %, sinusoid 86 %, unequal double peak 52 %, narrow minimum 21 %. Even at 1.75 mag a narrow minimum is found in only 32 %.
- **Visit spacing.** At a repeat time of 3.74 h a 1.0 mag sinusoid is found in 28 % of cases from merged visits and 65 % from single exposures. The main test uses merged visits, so this is a clear improvement for a later study.

The rates come from the error model. 5,754 variable sources injected into the real images agree with it: the largest of 36 deviations is 2.9σ.

## P1-417

Three visits are steady at 0.087 µJy. Visit 66308, 3.8 h after the last of them, gives 0.021 ± 0.010 µJy. The contrast fixed in advance is −0.060 ± 0.013 µJy.
The frozen rule needed an upper limit below 0.5 for "large fade supported". The limit is 0.548, so the verdict stays **"fade visible, size unclear"**. Details are on the [P1-417 page](P1-417.md).

## Scientific context

- [HYP] At 42 au with albedo 0.1, VIS 26 corresponds to roughly 45 km. Both values are assumptions. Short-term variability is poorly sampled at this size.
- The shares broadly agree with earlier work. [FOSSIL III](https://doi.org/10.3847/1538-4365/acda1e) gives periods for 29 of 371 objects, 11.2 h on average. [Thirouin & Sheppard](https://arxiv.org/abs/1904.02207) report ranges below 0.2 mag for 65 % of trans-Neptunian objects and 36 % of cold classicals. Batch A gives about 51 %. Samples, definitions and time spans differ, so this is a rough comparison.
- Few objects exceed 1 mag. This does not give a contact-binary fraction, because narrow minima are missed and viewing angles are unknown.

## Limitations and implications

1. **Same exposures.** Discovery, supplied magnitudes and this study share photons. The agreement with the supplied magnitudes (r = 0.46 within batch A objects, 0.78 in batch B) shows consistency of two reductions only.
2. **Selected sample.** All fractions describe these candidates, not the trans-Neptunian population. The candidates remain unconfirmed.
3. **Shapes.** Range and repeat-time estimates assume near-sinusoidal curves.
4. **Visits without a supplied position** are weaker because extrapolated positions are less accurate.
5. **One inspection.** Images were checked once on thumbnails, without a second reader.
6. **Error tail.** 5 of 4,380 empty tracks have p < 5 × 10⁻⁴, where about 2 are expected. The cause is rare pixel artefacts.
7. **Absolute magnitudes** are good to about 0.1 mag. The study relies on relative flux.
8. **Not used:** NISP images and dynamical classes.

**What would change the assessment.** For P1-417, continuous coverage for 12–24 h to below magnitude 28, to see whether it recovers and fades again.
For the sample, a time span of several days that avoids an even 3.74 h spacing. Both first need longer orbital arcs.

## Changes and failed attempts

- One PSF per detector was unstable for lack of stars and was replaced by a model that varies smoothly over the focal plane.
- The first photometry engine took 12–23 s per track. The replacement takes 0.7 s and agrees to 0.1σ.
- Two coding errors were corrected after the freeze: the range normalisation of the double-peaked model and the boolean test that assigns robustness classes. No threshold changed.
- Added after the results were seen, and exploratory: structure function, repeat time, range distribution, recentring, and the P1-417 supplements.

The full record is in [changes.md](changes.md).
