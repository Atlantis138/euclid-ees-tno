# euclid-ees-tno

A search for trans-Neptunian objects (TNOs) in the public **Euclid DR1 Ecliptic Euclid
Survey (EES)**, with archival verification of the candidates. Private research repository.

> Note on the name: the survey is the *Ecliptic Euclid Survey* (EES). The original working
> directory was `euclid-ees/`.

## Status in one paragraph

The full EES (144 of 149 observations, 16.01 deg², VIS ≲ 26.5) has been searched. The search
found 21 known TNOs and **565 unidentified candidate tracks**, none individually confirmed.
At population level, NISP purity is about 1 in the two magnitude bins where the test has
power. The most-studied candidate, **P1-574**, is linked in archival Subaru, DES and CFHT
images. It is supported in 2016–2023 by two independent analyses (some of the review statistics are post hoc), while its 2004 epoch is
disputed. **It remains an unconfirmed candidate.** Nothing has been submitted to the MPC. For details see
[`docs/STATUS.md`](docs/STATUS.md).

## Where to start (new researchers)

1. [`docs/STATUS.md`](docs/STATUS.md): what we currently believe, and the evidence labels.
2. [`docs/HISTORY.md`](docs/HISTORY.md): timeline, phase logic, identifier conventions.
3. [`docs/P1-574.md`](docs/P1-574.md): the candidate dossier, epoch by epoch.
4. [`docs/CONSTRAINTS.md`](docs/CONSTRAINTS.md): every rule and decision, and whether it still applies.
5. [`docs/OPEN_ISSUES.md`](docs/OPEN_ISSUES.md): items awaiting the owner's decision, and open questions.
6. [`docs/METHODS.md`](docs/METHODS.md), [`docs/RESULTS.md`](docs/RESULTS.md): methods and the full results, failures included.
7. [`docs/DATA.md`](docs/DATA.md), [`docs/REPRODUCIBILITY.md`](docs/REPRODUCIBILITY.md): data provenance, storage, environment.

A browsable summary with figures and interactive charts is published at
<https://atlantis138.github.io/euclid-ees-tno/> (source in `site/`; see below).

You should not need to read the archived reports to continue the work. When you need the
details, `docs/` cites the exact archived file.

## Repository layout

```
README.md            this file
AGENTS.md            operating rules for AI agents (Codex, Claude Code, others)
CLAUDE.md            Claude Code entry point (defers to AGENTS.md)
docs/                formal, current documentation (English)
studies/             new pre-registered studies: PROTOCOL → code/config → results → REPORT
archive/             READ-ONLY original record, with full git history
  euclid-ees/          original Chinese plans, reports, decisions, code, data, figures, web pages
  provenance/          commit map (original ↔ migrated SHAs), source refs, cache anchors
  translations/        English translations of the frozen protocols
  SHA256SUMS           byte-integrity manifest of archive/euclid-ees
site/                project website (presentation only; built by .github/workflows/pages.yml)
env/                 Python requirements
tools/verify_archive.py
tools/build_site_data.py   derives site/data/*.json from archived results (read-only)
tools/make_p1574_stamps.py display stamps of P1-574 from Euclid DR1 (run by hand; output committed)
```

**Website.** `site/` is presentation only. It never feeds back into the research: the
workflow copies `site/` and a read-only copy of `archive/euclid-ees/` into a temporary
directory and publishes that. It adds no new results; the only drawing not in the archive
is a two-body orbit illustration, labelled as such. The P1-574 discovery stamps in
`site/img/p1574/` (about 120 KB, with `site/data/p1574_euclid.json`) are display images cut
from the public Euclid DR1 VIS stacks on NASA IRSA's S3 bucket by `tools/make_p1574_stamps.py`,
which reuses the archived `pipeline/common.py` with the original page's stamp settings. They
are not measurements and are not part of the archive. If the site and `docs/` disagree,
`docs/` is authoritative. Rebuild the data with `python3 tools/build_site_data.py`.

## Provenance

Migrated on 2026-12-11 from `Atlantis138/my-pages` (`euclid-ees/`, `main` at `529a87d`).
The 152 original commits were kept with their messages, authors and dates. The original repository was not modified.
Pixel cache: `Atlantis138/hscla-cache`. See [`archive/README.md`](archive/README.md).

## Acknowledgements

This work uses ESA Euclid DR1 public data (via ESA and NASA/IPAC IRSA), Gaia DR3, JPL
Horizons/SBDB/DE440, IMCCE SkyBoT, the MPC, the NSF NOIRLab Astro Data Archive (DECam, DES),
the Hyper Suprime-Cam Legacy Archive (Subaru Telescope, NAOJ), CADC (CFHT MegaPrime), and the
DESI Legacy Imaging Surveys DR10. The full acknowledgement texts are in the archived reports.
