# Studies

New research happens here, one directory per study: `studies/YYYY-MM-DD-short-name/`.
Copy `_template/` to start one.

```
studies/2026-12-20-p1574-cfht2004/
  PROTOCOL.md     frozen before any data is inspected; amendments appended, never edited
  code/           scripts; --work and --out arguments, no hard-coded paths
  config/         parameters, seeds, input lists (frozen with the protocol)
  results/        small outputs: JSON, CSV, PNG, MANIFEST.json of external inputs
  REPORT.md       results labelled [OBS]/[CALC]/[STAT]/[HYP]; deviations from the protocol
```

Workflow:

1. Write `PROTOCOL.md` and `config/`, then commit them **before** you fetch or look at the data the protocol judges (G-01). The commit hash is the freeze proof.
2. Run. Large files go to `$WORK`, never into git.
3. Append any amendment to `PROTOCOL.md` under a dated heading. Say what had already been seen, and keep the results under the frozen rule (G-02, G-03).
4. Write `REPORT.md`. Then update `docs/STATUS.md`, add new rules to `docs/CONSTRAINTS.md`, and update `docs/OPEN_ISSUES.md` in the same commit or pull request.

A study may import or copy code from `archive/euclid-ees/` but must not modify the archive.
Copy the code into `code/` and note the source path and migrated commit.
