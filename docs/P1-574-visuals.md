# P1-574 visual evidence

The bilingual timeline displays existing results. Its illustrations have no role in
selecting observations or fitting [orbit B](../orbits/p1574.json). For the scientific
tests and exclusions see [the evidence record](P1-574.md).

## Sky and time plots

From the repository root, use a dedicated scratch directory and the DE440s kernel
specified by the archived validation code. Install the corresponding study dependencies
including Astropy, jplephem, SciPy, NumPy, requests and Pillow.

```sh
python3 tools/p1574_sky.py "$cache/tengine" "$cache/check04/de440s.bsp"
```

The script copies the archived projection code into scratch space, verifies the
kernel digest, and samples geocentric directions every three days from the first
measurement through the last (including the endpoint). The time plot separates
nearly coincident parts of the sky path. The orange points in
[the plot data](../site/data/p1574_sky.json) are actual observer directions from
[the astrometry table](../brief/supplement/astrometry.csv), filtered by adopted
group and checked against all group counts. The script also checks the topocentric
ground predictions to within one arcsecond as a rendering sanity check.
The heliocentric two-body illustration uses the site's existing orbit data.
The two-viewpoint panel plots angular offsets relative to the first VIS measurement.
Exposure times differ, so the separation includes motion. See the archived
[Phase 1 pilot code](../archive/euclid-ees/pipeline/25_decam_pilot.py) for the distance analysis.

## Exposure strips

The six VIS stacks use [the existing stamp renderer](../tools/make_p1574_stamps.py).
For ground inputs use the published [frame manifest](../site/data/p1574_frames.json).
Each entry records the exposure or visit ID, time, band, input FITS SHA-256,
predicted coordinates and marker position as a fraction from the top left.
Checksums refer to local inputs including server cutouts or extracted CCDs.
Archive repackaging can change these bytes.

1. Prepare the study caches following the original instructions in
   [2004](../studies/2026-12-12-p1574-cfht2004),
   [2010](../studies/2026-12-12-p1574-cfht2010-validation) and
   [the early search](../studies/2026-12-12-p1574-early-search).
   Use subdirectories `check04`, `cfhtcheck` and `early574` respectively.
   Keep the FITS cutouts and early-search registration files (`.diag.npz`).
2. Run `python3 tools/p1574_fetch.py "$cache"` for the later frames. This uses
   NOIRLab HDUs from the photometry and validation tables, CADC cutouts and HSC
   archives. Supply HSCLA_USERNAME and HSCLA_PASSWORD for HSCLA and HSCSSP_USERNAME
   and HSCSSP_PASSWORD for PDR3 through the environment. Keep the cache private.
   The 2019 warps use 28 arcsecond half-widths. The 2020 CORR cutouts retain
   230 × 230 pixels where available. Six evenly spaced visit indices represent
   each 2020 night. October 2019 is sampled and November includes all six visits.
3. Run `python3 tools/p1574_frames.py "$cache"`. Keep unrelated FITS files out of
   `tpixels`. Compare the regenerated manifest with the checked-in one.

Ground images use a 16 or 20 arcsecond square, north up and east left.
The renderer uses FITS WCS with the study's local shifts for 2004, 2010 and
2017 CFHT, and the stored tangent-plane calibration for early-search frames.
Same-night strips use a common sky grid. Seasonal strips recenter each image.
Bilinear sampling, Gaussian smoothing (0.22 arcsecond sigma) and per-frame
median/MAD asinh contrast aid visibility. Missing coverage is transparent.
The December 2023 display stack averages eight noise-normalized r and i frames
on the fixed grid. Its contrast is rescaled after averaging. The quoted S/N
comes from the pilot, not this illustration. Markers indicate predictions,
including in non-detections. Neither a moving marker nor a recentered spot
establishes motion. Use the linked study measurements for inference.
