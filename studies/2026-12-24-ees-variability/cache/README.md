# Measurement cache

Intermediate results that let the statistics be rerun without downloading images (85 GB). About 125 MB in parts below 10 MB.

```bash
python cache/restore.py --work "$WORK"                    # all archives, about 480 MB unpacked
python cache/restore.py --work "$WORK" --only targets     # one group
python cache/restore.py --verify-only
```

| Archive | Content |
|---|---|
| `targets` | photometry of the 532 objects with all variants, pixel-level check, registration, zero points |
| `matched` | constant sources injected next to each object; the null distribution |
| `hold` | holdout and development controls, field stars |
| `recentre` | every visit measured again at the position found in the image |
| `case`, `grid` | P1-417 and one pilot, with image cut-outs and injection grids |
| `strips_P1-417` | the 17 image strips of P1-417 (SCI, RMS, FLG), needed by `s35` and `s36` |
| `psf` | point-spread function and star measurements |
| `headers` | 593 × 144 quadrant headers with the real WCS |

The files are Python pickles and NumPy arrays. Unpickling runs code, so load them only from this repository.
Not included: image strips of the other objects (14 GB) and source lists (94 MB). `s03_strips.py` and `s04_sources.py` recreate them from the public archive.
