# Input package

The research package this study started from: task text, data and checks. `python3 tools/audit.py` verifies it.

| File | Content |
|---|---|
| `data/targets.csv` | 532 objects by P1 name, with batch, role, Phase 1 status and submission identifier (`trkSub`). **The only place where the two names are linked** |
| `data/positions.csv` | 7,380 positions with errors |
| `data/compare_only.csv` | supplied magnitudes, opened after the freeze |
| `data/plan.csv`, `inv.json`, `geom.json` | planned object–exposure pairs, exposure list and footprints |
| `checks/`, `tools/` | time sampling, P1-417 geometry, pilot stamps, and the supplied scripts |
| `CLAUDE_TASK.md`, `DATA.md` | task and data dictionary (Chinese). Columns are explained in `DATA.md` |

**Edited files.** Sentences that paraphrase private letters were removed from `CLAUDE_TASK.md` (marked 〔此处删去…〕) and one from `DATA.md`.
`SHA256SUMS` lists the files as stored here. The originals had SHA-256 `5c2809e8…` and `2a86e939…`. All data files are unchanged.

**Use of the positions.** The positions and magnitudes in `positions.csv` and `compare_only.csv` were measured by collaborators, not by this project. Credit them accordingly.
**Do not submit them to the MPC.** Ask Wenhan Peng about their reporting status first.

The rules on private handling in `CLAUDE_TASK.md` and `START_HERE.txt` applied while the study was running. The project lead approved publication afterwards.
