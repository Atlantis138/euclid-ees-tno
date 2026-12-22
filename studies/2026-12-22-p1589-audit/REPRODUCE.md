# Reproducing the P1-589 follow-up

Use the source in this directory and the [original study](../2026-12-22-p1589/REPRODUCE.md) from this branch. The original study is pinned at a54b217. The audit imports that study's orbit and image modules and its P1-583 dependencies, reads its outputs as fixed inputs and writes here. Leave the original results directory intact. All dates are UTC unless a different time scale is specified. Code execution and this report are local. No transmission of astrometry is part of the procedure.

## Offline checks

Run from this directory in a disposable checkout. The archived tree remains read-only. The two evidence checks below use Python, NumPy and Pillow. Full replay uses the [original requirements](../2026-12-22-p1589/requirements.txt), Linux, Python 3.12, g++ and about 16 GB RAM.

```sh
export WORK=/path/to/the/original/p1589
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python ../2026-12-22-p1589/code/verify.py
python code/evidence.py verify
(cd ../.. && python3 tools/verify_archive.py)
```

To check retained responses, append `cache` to each study's Python verification command. This run used /workspace/scratch/p1589. Raw imagery, temporary score maps and public databases stay outside version control. The new working files use about 3 GB. The [manifest](results/MANIFEST.json) pins external inputs, responses and derived files. Its audit paths are relative to WORK, the three [service bodies](results/notice.json) to WORK/audit. The previous manifest pins the original pixels and metadata. The DECam score surface is a compressed NumPy file with axes s and t, arrays indexed [t,s], and a leading season axis in season and count. Respect the valid mask. JSON uses −999 for unavailable grid values where necessary.

## Full replay

Restore the original scratch data using the earlier instructions, including DE440s, observer information, original FITS and CORR inputs, motion.npz, three nightly mosaics for each search tile, NOIRLab metadata and Distant.txt. HSCLA access for recreating those earlier inputs uses environment credentials only. This follow-up can run without new HSCLA credentials if that cache is present. Start in a fresh output directory, with a fresh audit scratch subdirectory for a clean reduction. The common parser accepts `--out` for derived products and `--work` for the original shared scratch root. Keep the original results on the import path. Use the same output directory throughout.

```sh
export OUT="$WORK/audit-replay"
mkdir -p "$OUT"
run_audit_step() {
    local module="$1"
    shift
    python "code/$module.py" --out "$OUT" "$@"
}
run_audit_step access
run_audit_step notice
run_audit_step gaia
run_audit_step cross
run_audit_step local
run_audit_step null
run_audit_step risk
run_audit_step survey
run_audit_step survey ps
run_audit_step meta
run_audit_step meta eso
run_audit_step outer
run_audit_step outer_scan
run_audit_step psfetch control
run_audit_step psphot control
run_audit_step psfetch target
run_audit_step psphot target
run_audit_step width
run_audit_step templates
run_audit_step retry
run_audit_step difference control
run_audit_step recover control
run_audit_step difference target
run_audit_step recover target
run_audit_step itf_full
run_audit_step rubin
run_audit_step stripe
run_audit_step evidence freeze
cmp results/frozen.json "$OUT/frozen.json"
run_audit_step peak
run_audit_step stamps
run_audit_step registration
run_audit_step other_visits
run_audit_step oldtest
run_audit_step survey ps peak
run_audit_step psfetch peak
run_audit_step psphot peak
run_audit_step conditional
run_audit_step transfer
run_audit_step figures
run_audit_step evidence snapshot verify cache
```

[OBS] Numeric selections were frozen at 29854cb. Inspect stamps only after checking the frozen set. The comparison above assumes the same responses and numerical libraries. A different selection requires a new record and fresh decisions about its inspection. Do not overwrite the archived selection. Use `null reuse` only to recompute simulations from an already generated field.json. Requests reuse downloaded files. The notice probe always records a fresh direct response. The manifest uses all audit request logs in the chosen scratch directory, including failed attempts. Partial map products have per-CCD filenames and JSON metadata. Do not share those intermediate maps between altered templates, weights or algorithms.

[OBS] Remote availability, network timestamps, query ordering and rate limits can vary. In particular ten target frames used fallback r templates. The frozen template list controls comparison with the reported run. On a new download preserve and report any changed template choices. First versions of some probes were replaced by valid requests. Their error logs remain in the manifest. Server failures and new responses can prevent bitwise replay.

## Reading the evidence

- [Astrometric contrasts](results/cross.json), [Gaia offsets](results/gaia.json), [local extrapolations](results/local.json), [unrelated-object integrals](results/null.json), [replications](results/risk.json) and [nonlinear checks](results/null_refit.json) test different parts of the linkage.
- [PS1 index](results/panstarrs.json), [extra CCD index](results/chips.json), [new HDUs](results/outer_jobs.json), [Rubin footprints](results/rubin.json), [ITF fits](results/itf_full.json) and [additional opportunities](results/opportunities.json) document observational coverage. ITF row numbers are zero-based indices in the earlier recheck.json.
- [Transported orbit directions](results/transport.json), [score surface](results/surface.npz), [maximum](results/recover_target.json), [per-date influence](results/stamps_target.json), [star offsets](results/registration_target.json) and [sign and injection tests](results/conditional_target.json) support the post-hoc audit. The exact frozen list is [here](results/frozen.json). See [spread](results/spread.json) for the three adjacent trajectories. Positions of a model are predictions only.
