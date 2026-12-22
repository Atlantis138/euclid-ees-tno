# Reproducing the P1-599 extension

Run in this study directory. To check the stored evidence offline, use Python 3.12 or later with the standard library. No login or raw pixels are needed.

```bash
python3 code/verify.py
(cd ../.. && python3 tools/verify_archive.py)
```

The first command verifies the [file digests](results/SHA256.json), distinct exposure IDs, holdout boundary, controls, injection counts, quality selections and key outcomes. The second command is for a complete repository checkout. These integrity checks cannot recreate blinding or validate an identification.

## Inputs for a full replay

Work in a separate checkout on the work branch. The scripts write to this study's results directory. Use the previous [P1-599 instructions](../2026-12-22-p1599/REPRODUCE.md) and [manifest](../2026-12-22-p1599/results/MANIFEST.json) to populate CACHE. The exact code and derived inputs are from base d9e86af, including P1-583 link, P1-589 audit, and the read-only Euclid archive. The fast C++ library is compiled on first use with g++. Keep a separate, initially empty WORK. The large images stay outside git.

The [manifest](results/MANIFEST.json) records package versions, hashes, URLs, request bodies and errors by product key. The prior_cache keys refer to CACHE and the previous manifest. Supply the Eris cutouts under ERIS_CACHE/ps using the [P1-589 audit](../2026-12-22-p1589-audit/REPRODUCE.md) and the names and hashes in eris.json. The study reuses the previous DES and HSC cutouts and reads the previously downloaded ITF snapshot. Supply HSCLA_USERNAME, HSCLA_PASSWORD, HSCSSP_USERNAME and HSCSSP_PASSWORD via the environment only. All other endpoints used here are public.

A file already present in WORK is trusted by name. Shared cache reuse through the downloader checks the URL, query, range, POST body and digest. To reproduce the specific run, use the recorded responses. Network retries, service caps, new reductions, moving ITF snapshots, product IDs and unavailable images can change a new run. The recorded manifest captures the last request record per product, including logged errors. Its echoed HTTP status strings can be truncated. Generated tar metadata can also change without a change in science pixels.

## Order of operations

Set CACHE to the prior P1-599 scratch directory, WORK to new space, ERIS_CACHE to the earlier audit request directory, and TMPGRID to a large writable temporary directory. TMPGRID defaults to WORK. The grid matrices require about 1 GiB of space. The CPU implementation uses threaded downloads and small matrix blocks. Set BLAS threads according to the available machine. Do not reuse an old fast.so with different source.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir -p "$WORK" "${TMPGRID:-$WORK}"
python code/probes.py
python code/dirs.py dbdump/ dbdump/pdr3/ dbdump/pdr3_wide/ pdr3_wide/ la2020/ pdr3_wide/deepCoadd/ la2020/deepCoadd/ pdr3_wide/deepCoadd/HSC-R/9716/ la2020/deepCoadd/HSC-R/9716/
python code/pan.py
python code/panfetch.py
python code/psmeasure.py control
python code/psmeasure.py
python code/psmeasure.py view
python code/west.py
python code/west.py full
python code/missing.py
python code/meridian.py
python code/hscpaths.py
python code/hscpaths.py extra
python code/probemask.py
python code/noirplan.py
python code/cohort.py
python code/skydata.py gaia
python code/gaia_ext.py
python code/skydata.py ctrl
python code/skydata.py prior
python code/refretry.py prior
python code/decsky.py ctrl
python code/decsky.py prior
python code/refresh.py
python code/consensus.py ctrl
python code/consensus.py prior
python code/subaru.py SER SEG
python code/subaru.py Aug Nov18 Oct Nov
python code/staticcheck.py
python code/noirplan.py get cohort
python code/skydata.py new
python code/refretry.py new
python code/decsky.py new
python code/issues.py
python code/outlier.py
python code/rawplan.py
python code/rawplan.py get
python code/rawtest.py
python code/localfit.py first
python code/localfit.py powell
python code/localfit.py smooth
python code/plane.py
python code/rescan.py target score
python code/reverse.py
python code/joint.py build
python code/testjoint.py
python code/stability.py
python code/pointing.py
python code/itfcheck.py
python code/quality.py
python code/rematch.py
python code/dqtest.py
python code/plates.py
python code/gaia_check.py
python code/empirical.py target
python code/checkcal.py
```

The order above serializes partially overlapping downloads. meridian.py supersedes the rejected wide-field queries. refresh.py handles the earlier partial template and June calibration run. The first PSF localization failure is in plane_control_initial.json. The two unsuccessful empirical photometric controls are emp_SER_initial.json and emp_SER_wide.json. Use the code from ee7278d and 291b8d8 respectively to reproduce those failures in separate scratch copies. The initial localization used the first tied index before the change in 8f90a74. The recorded failures remain part of the study.

The stored grid IDs count only allowed cells, in NumPy row-major order. The radial coordinate is correlated with the range through the Cholesky factor of the two-parameter covariance. The resampling script holds the full-data cell eligibility fixed. The 2017 column is excluded from scoring and read for comparison after the freeze. FITS pixel positions are zero based. Reported offsets use east and north, in arcsec. For injection arrays named first_loss_or_pass the codes 0, 1, 2 and 3 mean first failure at joint, early, late and passage of all three score cuts, respectively.

Only for archiving a separate run, `python code/verify.py manifest` hashes successful files including the previous cache, and `python code/verify.py seal` writes a new digest inventory. Neither is needed to check the delivered results. Historical decisions are documented in [PROTOCOL.md](PROTOCOL.md) and in the git commits. A replay is post hoc.
