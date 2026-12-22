# Reproducing the P1-599 study

Use the work branch including the earlier P1-583 and P1-589 studies. Run from this directory. Verify the stored evidence with `python code/checks.py` and the original survey with `(cd ../.. && python3 tools/verify_archive.py)`. The first command uses Python 3.12, NumPy and Requests. It checks internal consistency and file digests, without contacting archives. This is distinct from a fresh scientific analysis.

## Replaying the reductions

Use a separate checkout to avoid modifying the frozen results. Versions and local input digests are in [checks.json](results/checks.json). Additionally install a C++ compiler with standard libraries. The scripts compile fast.cpp into the scratch directory at first use. Clear that **generated** library if changing the source. Supply HSCLA and HSCSSP credentials via the respective USERNAME and PASSWORD environment variables with the service name and underscore prefix. Do not put credentials in files or git. Set WORK to an empty writable location with room for the large images. The original run used a rolling working set and retained derivatives and logs. Optional P1589_CACHE points to an existing prior scratch cache. Reuse across studies requires matching URL, parameters, payload, range and SHA-256. Within WORK a completed file is reused by name, so never share it between studies.

The following commands replay the sequence on a fresh copy. They do not recreate blinding. The historical freezes in the git log establish which measurements were available at each decision. Use the original manifest to identify exact products. Public ITF, orbital elements, service responses and even generated cutout archive names can change. New data may change proposal indices. Verify coordinates and membership before using literal indices on a different snapshot. The fixed proposals are stored in the study for reproducibility.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python code/base.py
python code/family.py
python code/vis.py
python code/audit.py
python code/localvis.py
python code/p5.py
python code/itf.py
python code/fit.py
python code/screen.py
python code/retry.py
python code/distant.py
python code/foot.py
python code/probe.py
python code/scan.py
python code/search.py SER SEG
python code/stamps.py SER SEG
python code/identity.py
python code/auxiliary.py
python code/tiles.py 0 1 -1 2 -2 3 -3 4 -4
tiles='T+0 T+1 T-1 T+2 T-2 T+3 T-3 T+4 T-4'
python code/search.py $tiles
python code/inject.py T+0
python code/pipeline.py $tiles
python code/false.py SER SEG $tiles
python code/scorecard.py
python code/reveal.py T+0 69 90 112 0
python code/reveal.py T+2 10
python code/predict.py
python code/getnov.py
python code/hold.py SEG NOV
python code/hold.py SEG4 NOV4
python code/novinject.py
python code/novinject.py line
python code/skycheck.py
python code/recheck.py
python code/archives.py
python code/line.py
python code/noir.py old
python code/extension.py old
python code/more.py
python code/exact.py
python code/earlyget.py
python code/earlytest.py
python code/coincidence.py
python code/check17.py
python code/orbits.py
python code/withhold.py
python code/retry20.py
python code/coverage20.py
python code/evidence.py
python code/noir.py recent
python code/extension.py recent
python code/headers.py
python code/noir.py validation
python code/extension.py validation
python code/noir.py late
python code/june.py
python code/fixed.py old recent validation late
python code/post.py recent validation combine
```

The run interleaved independent tasks. For example, rolling.py processes complete DECam downloads as they arrive and calls extension.scan on the full list, and pipeline.py waits for the corresponding numerical results. The tile downloader waits when free space is low. Use small batches on constrained storage. After all numerical work, evidence checks and image exports, release.py accepts individual noncentral tile IDs and removes only checksum-verified scratch tar files with all derived results present. The original run released seven noncentral tar files. The study does not redistribute full Subaru or DECam images.

## File conventions

- MANIFEST.json records service requests, ranges, download digests and errors. The small header-only and larger warp records contain individual FITS hashes, dates and corners. The same visit may appear in several requests. A 404, timeout or empty science area has no photometric significance.
- T±n is an October R request, with positive n corresponding to increasing radial component at about 0.55 km/s per step. A suffix such as _69 is a zero-based entry in that tile's unrotated list. Each search file includes all six rotated trials.
- In HSC score vectors the entries are joint, early, late, even and odd in retained order. The missing-value markers in JSON are null or, in the DECam grids, −999. A window sentinel of −1000000 means no peak passing the split gates. A DECam paired maximum of −100 similarly means no passing sample. These are never physical values.
- In the DECam scan the integer index maps to s = (index − 860) × 0.004. Each displacement is applied to the entire profile. A single-index fraction after optimization is descriptive only. Use the distribution of scan maxima to discuss search trials.
- Archive time scales, detector masks and grade caps follow the repository rules. All displayed comparisons are local to this study. No recovered row is formatted for submission.

## Retrospective follow-up

After the first post.py pass and the freeze at 71e66d4, reproduce the follow-up in the same checkout and scratch location. The original profile index and the 2017-constrained index describe different paths even at the same numerical s.

```bash
python code/robust.py
python code/follow.py
python code/spare.py
python code/sparetest.py
python code/post.py old
python code/oldscan.py
python code/pictures.py
python code/offsetfit.py
python code/dedup.py v1
python code/dedup.py yse
python code/summaryplot.py
python code/base.py manifest
python code/checks.py raw
```

For a complete replay run the manifest and raw checks only after the last fetch. The deduplication pass writes separate scratch directories for the two variants. The 2017-constrained image fit uses the exact IDs saved by pictures.py. The original display lost two edge products of one physical exposure. No fitting uses them. Use checks.py seal only to record new output fingerprints in a new study copy. The unmodified results should pass checks.py without arguments.

The on-disk files with extension-free names in results/extra and results/early are JSON header records. The two access attempts for some 2020 fields have distinct keys. The final request ledger contains 1,386 logged products, 47 unresolved requests, 15 successes after errors and 393 checksum-verified reuses. The 1,332 still present at the final raw audit passed their hashes. Seven large tiles were checked before scratch release. A service failure alone says nothing about sky coverage.
