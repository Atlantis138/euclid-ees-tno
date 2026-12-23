# Studies

## Candidate follow-up on the work branch

Start with the [scientific assessment](../docs/STATUS.md) and [open questions](../docs/OPEN_ISSUES.md).
The search reports preserve the original criteria. Each follow-up records what was already
known when the next test was designed. All three objects remain unconfirmed.

| Candidate | What the images show [OBS] | Limit on interpretation [STAT] |
|---|---|---|
| [P1-583](../docs/STATUS.md#p1-583) | Additional VIS measurements and a possible Subaru counterpart | The tracklet failed follow-up. No secure extra night. |
| [P1-589](../docs/STATUS.md#p1-589) | A moving source in 61 Subaru exposures on 14–17 October 2020 | The withheld night tests the four-night motion. The association with Euclid also depends on the cross-year motion comparison. Radial velocity remains poorly constrained. |
| [P1-599](../docs/STATUS.md#p1-599) | A mover on 2 October 2019 and a retrospectively selected single image from 27 August 2017 | The November motion test and predictions from recent data alone failed. The preferred branch is useful for pointing. |

### Research record

The first hash identifies the initial protocol and configuration. The second identifies
the report. Follow the protocol links for amendments and the reports for intermediate
freezes, controls and results that failed selection.

| Study and report | Protocol → report | Images and measurements | Inputs and replay |
|---|---|---|---|
| [583 · VIS audit](2026-12-12-p1583-vis/REPORT.md) | [b8e2230](2026-12-12-p1583-vis/PROTOCOL.md) → `18962a5` | [Detector stamps](2026-12-12-p1583-vis/results/stamps.png) | [Manifest](2026-12-12-p1583-vis/results/MANIFEST.json) · [Replay](2026-12-12-p1583-vis/REPORT.md#reproduction) |
| [583 · Archival linkage](2026-12-12-p1583-link/REPORT.md) | [76fb540](2026-12-12-p1583-link/PROTOCOL.md) → `5a21b2c` | [Fields](2026-12-12-p1583-link/results/fields.png) · [Summary](2026-12-12-p1583-link/results/summary.json) | [Manifest](2026-12-12-p1583-link/results/MANIFEST.json) · [Replay](2026-12-12-p1583-link/REPRODUCE.md) |
| [589 · Four-night search](2026-12-22-p1589/REPORT.md) | [ad76a98](2026-12-22-p1589/PROTOCOL.md) → `a54b217` | [Withheld night](2026-12-22-p1589/results/hold.png) · [Astrometry](2026-12-22-p1589/results/astrometry.csv) · [Fit](2026-12-22-p1589/results/fit_link.json) | [Manifest](2026-12-22-p1589/results/MANIFEST.json) · [Replay](2026-12-22-p1589/REPRODUCE.md) |
| [589 · Cross-year audit](2026-12-22-p1589-audit/REPORT.md) | [eab06ae](2026-12-22-p1589-audit/PROTOCOL.md) → `defc15a` | [Motion tests](2026-12-22-p1589-audit/results/cross.json) · [Season tests](2026-12-22-p1589-audit/results/audit.png) · [DECam images](2026-12-22-p1589-audit/results/stamps_target.png) | [Manifest](2026-12-22-p1589-audit/results/MANIFEST.json) · [Replay](2026-12-22-p1589-audit/REPRODUCE.md) |
| [599 · Archival search](2026-12-22-p1599/REPORT.md) | [d034d35](2026-12-22-p1599/PROTOCOL.md) → `d9e86af` | [October mover](2026-12-22-p1599/results/T+0_69.png) · [November failure](2026-12-22-p1599/results/november.png) · [Conditional fits](2026-12-22-p1599/results/orbits.json) | [Manifest](2026-12-22-p1599/results/MANIFEST.json) · [Replay](2026-12-22-p1599/REPRODUCE.md) |
| [599 · Withhold 2017](2026-12-22-p1599-extension/REPORT.md) | [1aed44a](2026-12-22-p1599-extension/PROTOCOL.md) → `66523c6` | [Grid](2026-12-22-p1599-extension/results/grid.png) · [Subaru](2026-12-22-p1599-extension/results/subaru.png) · [Pointings](2026-12-22-p1599-extension/results/pointing.csv) | [Manifest](2026-12-22-p1599-extension/results/MANIFEST.json) · [Replay](2026-12-22-p1599-extension/REPRODUCE.md) |

### Checking the December 22 results

From the repository root, use Python 3.12 with NumPy, Requests and Pillow.
The [environment file](2026-12-22-p1589/requirements.txt) lists the full reduction stack.

```sh
python3 tools/verify_followups.py
python3 tools/verify_archive.py
```

The first command runs the four offline evidence checks in temporary scratch space.
The second verifies the protected survey archive. Neither retrieves images.
Add `--index` to the first command to check the SHA-256 of the HSC observation
index against both search manifests. This optional check requires the local Git
object for `8d8b9a2` from the main branch. A single-branch clone may lack that history.

For a full image replay use the instructions in table order. Keep the sibling
directories together. Both initial searches use the [583 orbit and detector code](2026-12-12-p1583-link/code/).
The 599 search also reads 589 coverage records. Its extension uses the earlier
PS1 control. Keep raw caches and credentials outside the repository.
A failed request leaves coverage unknown. The manifests and reports preserve these gaps.

## Starting a study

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
