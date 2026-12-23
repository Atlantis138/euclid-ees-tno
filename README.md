# Trans-Neptunian objects in the Ecliptic Euclid Survey

[Survey website](https://atlantis138.github.io/euclid-ees-tno/) · [中文](https://atlantis138.github.io/euclid-ees-tno/zh/) · [Track catalogue](https://atlantis138.github.io/euclid-ees-tno/candidates.html) · [Illustrated brief (PDF)](brief/Peng_2026_Euclid-EES_slow-movers_P1-574.pdf)

How many faint outer Solar System objects can Euclid detect near the ecliptic?
Can a few hours of apparent motion lead to a multi-year orbit? This search uses
public Euclid DR1 VIS images to measure the abundance and distances of slow movers.
Earlier ground-based images test the orbital predictions for **P1-574** and
[three additional candidates](studies/README.md#candidate-follow-up-on-the-work-branch).

## Survey results

The search covered **16.01 deg²** in 144 of 149 observations. Five lacked DR1 stacks.
Of 633 tracks, 21 match known TNOs, 47 were rejected and **565 remain in the candidate catalogue**.
The identifiers include rejected tracks, so the numeric suffix is not a rank.

| Measurement | Result | Interpretation |
|---|---|---|
| Completeness | VIS 26.49 ± 0.03 at 50% | Source injections in nine observations |
| Surface density [STAT] | 7.0 ± 0.7 deg⁻² to VIS 25 and 27.5 ± 1.4 deg⁻² to VIS 26 | Corrected for efficiency, with diffraction-spike losses still unmodelled |
| Distance [CALC] | 24–59 AU for 86 candidates with ≥3σ curvature | Typical uncertainty about 25%. Selection favours nearer objects |

NISP photometry supports high purity in two magnitude intervals (VIS 24.5–25 and 25.5–26).
It cannot establish motion for an individual source. DECam recovered only two of six
eligible known objects, leaving candidate associations uncertain.
See [selection and sensitivity](docs/METHODS.md), [full results](docs/RESULTS.md)
and the [machine-readable catalogue](site/data/candidates.json).

## P1-574 across seven years

[Euclid images](https://atlantis138.github.io/euclid-ees-tno/p1574.html#euclid) · [Epoch measurements](docs/P1-574.md) · [Orbit and residuals](https://atlantis138.github.io/euclid-ees-tno/p1574.html#orbit)

A VIS 24.2 source moved at 0.198″/h over 12.5 hours in December 2023.
An orbit fitted with three nights of Subaru imaging predicted the position on
a fourth night in October 2020 to **0.023″**. The adopted 2016–2023 solution
includes DES, Subaru, Euclid and an exploratory DECam position from 2023.
It gives **a = 43.077 ± 0.006 AU**, conditional on the linkage and error model.
The DES photometry remains discrepant and the evidence for extending the arc to 2004 is insufficient.

**Independent 2019 observations.** The evidence strongly supports identifying
P1-574 with [H200024](brief/supplement/itf_H200024.txt), a third-party tracklet in the
Minor Planet Center (MPC) Isolated Tracklet File. [Subaru images](site/img/p1574/hsc_ssp_2019-11-01.png)
show the moving source in all six visits, including one absent from the tracklet.
A [separate fit](studies/2026-12-11-p1574-refit-2019/REPORT.md) adds the five reported positions.
All candidates remain unconfirmed. This project has made no MPC submission.

## Other archival searches

The [study index](studies/README.md#research-record) links the protocols, image evidence,
measurements and reproduction instructions for P1-583, P1-589 and P1-599.
[OBS] Subaru recorded a mover on four nights in the P1-589 field and on one night
in the P1-599 field. [STAT] The [589](docs/STATUS.md#p1-589) and [599](docs/STATUS.md#p1-599)
associations across years remain conditional. P1-583 has no secure additional night.

## Data and reproducibility

- **Measurements** · [Astrometry (CSV)](brief/supplement/astrometry.csv) · [Exposure index](brief/supplement/observation_index.csv) · [Orbit solutions](brief/supplement/orbits.json) · [Missing products](brief/supplement/MISSING.md)
- **Reproduction** · [Data sources and storage](docs/DATA.md) · [Environment and instructions](docs/REPRODUCIBILITY.md). The original source catalogues require re-extraction.
- **Research record** · [Scientific assessment](docs/STATUS.md) · [History and identifiers](docs/HISTORY.md) · [Selection rules and corrections](docs/CONSTRAINTS.md) · [Unresolved questions](docs/OPEN_ISSUES.md)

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
is a two-body orbit illustration, labelled as such. The P1-574 VIS cutouts in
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
