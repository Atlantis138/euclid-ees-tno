# Archive: original research record (read-only)

This directory holds the **original, unmodified** research record of the Euclid EES
trans-Neptunian object (TNO) search, migrated from `Atlantis138/my-pages`. Nothing under
`archive/euclid-ees/` may be edited, renamed, reformatted or deleted. New work goes in
`studies/`, and new interpretation goes in `docs/`.

`tools/verify_archive.py` checks every file against `archive/SHA256SUMS`. Run it before
you commit.

## What is here

| Path | Content |
|---|---|
| `euclid-ees/` | The original `euclid-ees/` directory, byte-identical to `my-pages` `main` at `529a87d` (see "Source snapshot" below). Chinese-language plans, reports, decision logs, pipeline code, data products, figures, and the original web pages. |
| `provenance/commit-map.tsv` | Every original commit that touched `euclid-ees/`, with its original SHA in `my-pages`, the SHA it has in this repository, date, author, whether it is on `my-pages` `main`, and its subject line. |
| `provenance/my-pages-refs-at-migration.txt` | Output of `git ls-remote` on `my-pages` at migration time (2026-12-11). |
| `provenance/my-pages-root-files/` | Repository-root files from `my-pages` that affected this project but lived outside `euclid-ees/`: the `.gitignore` (which excluded `euclid-ees/pipeline/work`), `.claude/settings.json` (agent permissions), and the line of the root README that described the project. |
| `provenance/hscla-cache/` | Integrity anchor for the external pixel cache `Atlantis138/hscla-cache`: its README (Chinese original), the `SHA256SUMS` of its archive parts, and a summary of its `manifest.json`. |
| `translations/` | English translations of the shorter frozen protocols. Each one names its source file. The Chinese original takes precedence. |

## Source snapshot

- Source repository: `https://github.com/Atlantis138/my-pages` (left unchanged by the migration).
- Research content: the `euclid-ees/` directory only. `tno-discovery/` belongs to a separate, earlier ZTF project and was deliberately **not** migrated. Earlier lessons from that project are quoted in `PHASE0_PLAN.md §5`.
- Refs that contain research commits:

| Original ref | Tip at migration | Relation | Migrated as |
|---|---|---|---|
| `main` | `529a87d` (2026-12-11 04:00 UTC) | Everything: Phases 0–2, external verification, the Codex Subaru/DES/CFHT work, and the completed `review574/` zero-trust review | this branch's archive history (migrated tip `83405c6`) |
| `claude/jolly-rubin-q9dtjn` | `529a87d` | Same commit as `main` (the review branch was merged on 12-11 at 04:00) | — |
| `claude/ees-phase0-external-verification-4kq3tl` | `a1f1c10` | Fully merged into `main` | contained in this history |

All other `my-pages` branches were checked and have no commits that touch `euclid-ees/` and are missing from `main`.

- Method: `git filter-repo --path euclid-ees/ --path-rename euclid-ees/:archive/euclid-ees/`
  was run on a **full (unshallowed)** clone. It kept the 152 commits that touched the directory, with their original messages, authors and dates; the root is the Phase 0 plan (`3a2eab0`, 2026-12-09 15:32 UTC). Commit SHAs changed because the paths changed, and `provenance/commit-map.tsv` maps each one. Verified at migration: the git tree hash of `archive/euclid-ees` equals that of `euclid-ees` at the original ref (`9a26413…` for `main`, `d8bc9c4…` for the external-verification branch), so the content is byte-identical.

## Known gaps in the original record (do not "repair")

1. The first Codex Subaru search protocol (`subaru/SEARCH_PROTOCOL.md`) was committed in the same commit as its results (`e29e545`), so git does not show that it was frozen first (review finding R0).
2. Files under `pipeline/work/`, raw FITS and source catalogues (about 11 GB) were never committed. `docs/DATA.md` lists what exists only as external caches or must be re-derived.
3. Result files carry no download timestamps, so git bounds only when pixels were first read (review R0).

Note for future migrations: the cloud checkout of `my-pages` was **shallow**. In that checkout, Phase 1 commit `e424f60` looked like a parentless root, which suggested that Phase 1's early history was missing. After `git fetch --unshallow` the full history is present and the pre-registration times are confirmed (`edbe97a` 01:52 UTC). Always unshallow before auditing history.

## Attribution

Commits are by Claude agents (Claude Code) and by Codex. The five Codex commits (`subaru/`) were made under the repository owner's git identity. `docs/HISTORY.md` says which agent did which part.

## If the original repository changes again

If new `euclid-ees/` commits appear in `my-pages`, import them **into `archive/`** with the same filter-repo mapping, starting from a full (unshallowed) clone. Do not copy them by hand. Then regenerate `provenance/commit-map.tsv` and `SHA256SUMS`, and record the import in the log of `docs/CONSTRAINTS.md`.
