# Reproduce the P1-589 search

Run from this directory in a disposable checkout of the work branch. The retained evidence is readable offline. Run `python code/verify.py` to check the numeric evidence without downloading images. Use `python code/verify.py cache` with the original WORK to check the raw response hashes as well. The raw products and generated cubes are deliberately outside git.

## Environment

This run used Linux, g++, Python 3.12.14 and the versions below. Allow about 25 GB scratch, 16 GB RAM and several cores. Set HSCLA_USERNAME and HSCLA_PASSWORD in the environment for the la2020 archive. The optional HSC-SSP probe uses HSCSSP_USERNAME and HSCSSP_PASSWORD. Keep credentials outside logs and git. Use a fresh WORK for a full rerun. Cached products, filtered cubes and the compiled library are reused by filename. Clear that ambiguity by changing WORK on a code or input change.

```sh
export WORK=/path/to/external/p1589
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -m pip install -r requirements.txt
git cat-file -e 8d8b9a2199358a5fd44b88e6f93feecca6a407b5^{commit}
```

The pinned index lives on the main history. Fetch that history first if the object is missing. The science code reads that file via git show. It also imports orbit.py, el.py and chip.py from the sibling P1-583 linkage study at base 5a21b2c, with a target-specific input adapter. No archived pipeline is run. All Python entry points accept `--work DIR` and `--out DIR`. Use a single output directory throughout. Default outputs go to results, so use a separate checkout or pass --out for a rerun. The modules in one-line commands accept the same arguments after the quoted string.

## Order of operations

These are replication instructions. The original chronological gates are in PROTOCOL.md and git. To reproduce a blind gate start with an empty output directory and avoid inspecting later products. Downloads may take much longer than the fits. A successful server response can differ from the archived snapshot, especially MPC files, Horizons results, versioned InstCal products and generated tar paths.

```sh
python code/base.py
python code/vis.py
python code/audit.py
python code/p5.py
python code/family.py
python code/motions.py
python code/hs.py map
python code/known.py
python code/hs.py get 15,044 16,043 17,043
python code/stack.py
python code/search.py prep test
python code/search.py sweep test
python code/vet.py control
python code/distant.py
python code/itf.py
python code/fit.py
python code/screen.py
python code/hs.py get 15,025 16,024,025 17,024,032
python code/search.py prep central
python code/search.py sweep central
python code/shortlist.py central
```

Central numerical shortlist frozen in 04eadd9. No 14 October image is required here. Training panels are generated only after selection. The additional tiles were retained as separate search diagnostics.

```sh
python code/vet.py train
python code/inject.py
python code/predict.py
python code/archives.py
python code/plan.py train
python code/hs.py get 15,018,024,013 16,018,032,017 17,031,025,018,017
for tile in east south west
do
  python code/search.py prep "$tile"
  python code/search.py sweep "$tile"
  python code/shortlist.py "$tile"
done
```

Prediction frozen in 25991a1. Inspect the 14th only now. link.py checks the numerical gate and writes the six-parameter solution, covariance, sensitivity tests, CSV and profile. Visual evidence for the moving point source is also required.

```sh
PYTHONPATH=code python -c "from hs import *; print(head((anchors(True,14)[0],'019')))"
python code/hs.py get 14,019
python code/vet.py hold 019
python code/link.py
python code/identity.py
python code/checks.py
python code/recheck.py
python code/static.py
python code/alternates.py
python code/consistency.py
python code/blind_inject.py   # post-hoc proposal audit
python code/refine_itf.py
python code/epochs.py
python code/figures.py
```

The independent extension uses fit_link.json from fff16bd and the pre-reveal pointing list window_train.json. Keep the original season split and pointing limits. A jobs file is incremental and must have the full exposure count before its scan. No withheld-season pixel statistic until the training result is fixed.

```sh
python code/noir.py old
python code/extension.py old
python code/noir.py recent
python code/extension.py recent
# Freeze the result of the preceding scan.
python code/noir.py validation
python code/extension.py validation
python code/subextra.py
PYTHONPATH=code python -c "from subextra import *; dump(O/'centerprobe.json',warp(('probe',9.87306729,6.13200733,5,'R',False)))"
python code/more.py
python code/extra_epochs.py
python code/hscla_list.py
python code/logs.py
python code/bores.py
python code/warpscan.py control
python code/warpscan.py scan
python code/auxiliary.py get
python code/auxiliary.py phot
python code/late.py
python code/june.py  # after freezing both numerical peaks
python code/extension_plot.py
python code/base.py manifest
python code/snapshot.py
python code/verify.py cache
```

## Data and interpretation

- [MANIFEST.json](results/MANIFEST.json) includes the pinned index hash, query bodies, range headers, timestamps, byte counts, response SHA-256 hashes and logged request errors. Some archives dynamically package cutouts. Compare member identifiers and geometry as well as hashes. The optional probes retry transient errors and may produce different coverage on replay. Keep original failures visible.
- VIS byte ranges contain headers and rows of the science, RMS and flag planes. HSC CORR inputs retain mask and variance. The CCD list for each search is in search.py. The measurement inputs are identified per frame in hold.json and training.json. The HSC cache from the P1-574 project is unnecessary.
- Dates in astrometry.csv are UTC MJD. The final two columns are model minus measurement on the east and north axes. The VIS floor is shared within group. The HSC error is a nightly floor. Never use this file together with the constituent stack positions or treat all 61 exposures as independent orbit points.
- The archive search uses the signed profile coordinate s, an increment to the solar-relative line-of-sight component in units of the leading formal covariance direction. For every s the other five parameters are refitted. The scan files use −999 for missing values and −100 for no passing paired statistic. Missing data are not fluxes. The stored fixed tail at an optimized grid point has no inferential role.
- Unavailable metadata and failed requests are coverage gaps. The original sky checks include one failed SkyBoT reply and a successful retry in sky_check.json. Work files can be retained privately to reproduce an exact snapshot. Do not publish a credential-protected product or forward any astrometry.

The optional snapshot command makes a local tar of the mutable catalogues, Horizons and archive metadata, index and request logs, including three small Legacy Surveys reference images, excluding the original survey frames, credentials and ephemeris kernel. See [snapshot.json](results/snapshot.json) for its hash in this run. If replaying on a different machine, unpack it into an otherwise empty private WORK before running the commands. The retained logs include old failures and do not eliminate the need for authenticated pixel retrieval. A regenerated snapshot may have a different tar hash because member times and service replies change.
