# CLAUDE.md

All project rules are in **[AGENTS.md](AGENTS.md)**, and they apply to Claude Code in full.
Read it first, then `docs/STATUS.md`, `docs/CONSTRAINTS.md` and `docs/OPEN_ISSUES.md`.

Claude Code specifics:

- Reply to the owner in Chinese. Write repository content in English.
- Run long jobs (downloads, scans) in the background and monitor them instead of waiting in the foreground. Push small results at checkpoints.
- When the owner asks for a "review" or "verification", the default is a new pre-registered study under `studies/`, not edits to existing documents.
- Before finishing a task, run `python3 tools/verify_archive.py`, and check that `docs/STATUS.md` and `docs/OPEN_ISSUES.md` reflect anything you changed.
