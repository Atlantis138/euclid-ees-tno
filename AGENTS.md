# AGENTS.md: rules for AI agents working in this repository

Applies to every agent (Codex, Claude Code, others) in any environment. Read this file, then
`docs/STATUS.md`, `docs/CONSTRAINTS.md` and `docs/OPEN_ISSUES.md` before you do anything.

## 1. Non-negotiables

1. **The archive is read-only.** Never edit, move, reformat or delete anything under `archive/euclid-ees/`. Run `python3 tools/verify_archive.py` before every commit, and it must pass. Do not run archived scripts in place, because they write next to themselves. Copy them to `$WORK` (`docs/REPRODUCIBILITY.md §3`).
2. **Candidates stay candidates.** Every candidate, **including P1-574**, is unconfirmed. Never write "confirmed", "discovered", "new TNO" or similar as established fact. Label claims **[OBS] / [CALC] / [STAT] / [HYP]** (`docs/STATUS.md`).
3. **Pre-register.** Commit a study's `PROTOCOL.md` and config before you fetch or inspect the data it judges. Amendments are appended with time, what had been seen and why. Results under the frozen rule are always reported. Post-hoc statistics stay labelled and capped (G-01 to G-03).
4. **No new science without a request.** Do not start new experiments or change conclusions on your own initiative. Ask the owner (the project lead) first.
5. **No MPC submission** and no external publication of results without the owner's explicit decision (G-09).
6. **Report failures.** Failures, null results and uncertainties are reported, never hidden or smoothed over (G-08). Never fill a failed step with simulated data.
7. **Conflicts go to the owner.** If you find a conflict or ambiguity, add it to `docs/OPEN_ISSUES.md` as an `R-` item. Do not resolve it silently.
8. **No secrets in git.** Credentials come from environment variables only (`HSCLA_USERNAME`, `HSCLA_PASSWORD`).

## 2. Language

- New documents, code, comments, file names, figures and commit messages: **English**. Exception: the Chinese pages of the website (`site/zh/`), at the owner's request.
- Archived Chinese material stays as it is. Translations go in `archive/translations/`, and name their source and its SHA-256.
- Talk to the project owner in **Chinese** (中文).

## 3. Where things go

| Kind | Location |
|---|---|
| Current scientific state | `docs/STATUS.md` (update it whenever a study changes a belief) |
| Rules and decisions | `docs/CONSTRAINTS.md`: new IDs, a status, a source. Never renumber old IDs |
| Owner decisions needed / open questions | `docs/OPEN_ISSUES.md` (`R-`, `Q-`) |
| New analysis | `studies/YYYY-MM-DD-name/` (copy `studies/_template/`) |
| Large data | `$WORK` (default `/tmp/euclid-ees-tno-work`) or external caches (`docs/DATA.md`), never git |
| Website (presentation only) | `site/`; data via `tools/build_site_data.py`. Never put new results there first: a result enters `docs/` through a study, then the site may show it. When `docs/STATUS.md` changes, check the site's wording still matches. The site is bilingual by owner request: every page in `site/` has a Chinese twin in `site/zh/`; update both |

## 4. Working in ephemeral cloud environments

- Containers are reclaimed. Commit and push small results often, on the assigned branch.
- Large downloads: stream, process, delete. Keep the working set under about 30 GB. Resume after interruption with completion markers.
- Before auditing history, make sure the clone is not shallow (`git rev-parse --is-shallow-repository`, then `git fetch --unshallow`). A shallow clone once made a nonexistent "history gap" appear during the migration.
- Pixel cache: `Atlantis138/hscla-cache`. Clone it outside this repo, only when needed (about 0.8 GB). Restore with `restore.py`.
- External archives are flaky (HSCLA 502/503/504, SMOKA 503, SkyBoT 204, JPL timeouts). Retry with backoff, log the failures in results, and never report a failed query as "no data".

## 5. Science conventions you will get wrong if you skip them

- The Euclid observer is Horizons `500@-680`. Euclid VIS mid-time = start + EXPTIME/2 **+ 9.3 s**. HSC `DATE-AVG` is TAI.
- The track model needs the observer-acceleration term (k = C/Δ). Compute the Sun direction in GCRS.
- `known.json` rates are not epoch rates. Known-object identification needs a good orbit **and** consistent motion (K-02).
- NISP cannot show motion. The old NISP "confirmation" claims are withdrawn (W-02, W-03).
- Blank and null distributions are heavy-tailed. Never turn a peak S/N into a global false-alarm probability.
- Run any automated vetting on known real objects first (G-05).

## 6. Commits

- English, imperative subject, with the study ID if relevant (`p1574-cfht2004: freeze protocol`).
- Keep the protocol-freeze commit separate from the results commit, so the freeze is provable.
