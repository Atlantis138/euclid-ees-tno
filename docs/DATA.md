# Data provenance and storage plan

## 1. Principle: store manifests, not re-downloadable pixels

| Tier | What | Where | Rule |
|---|---|---|---|
| **T0: git (this repo)** | Documents, code, configs, small derived results (JSON/CSV/PNG; one file should stay under about 10 MB, the repo well under 1 GB) | `docs/`, `studies/`, `archive/` | Everything a reviewer needs to check a conclusion without big downloads |
| **T1: public archives (re-fetchable)** | Euclid DR1 (IRSA S3, ESA), NOIRLab DECam/DES, CADC CFHT, Legacy Surveys, Gaia, JPL | Remote, never copied into git | Commit **manifests**: product IDs, URLs, query text, sizes, checksums. Many already exist in the archive (see §2) |
| **T2: hard-to-refetch caches** | Data behind credentials or flaky services (HSCLA warps), or expensive reductions | Separate **private data repositories** of split, checksummed archives, like `Atlantis138/hscla-cache` | Immutable once published. A new version goes in a new repository or release, never a rewrite |
| **T3: regenerable intermediates** | Source catalogues (about 11 GB for Phase 1), stacks, scratch | Ephemeral working directories outside the repo | Re-derive from code + T1. Promote to T2 only if regeneration is costly *and* the result will be re-used |

**No paid service is used or required.** Options for later, all free at this scale, need the
owner's decision (`OPEN_ISSUES.md`):

- **GitHub Release assets** on a private data repository: files up to 2 GiB each, not part of git history, downloadable with `gh release download`. This is the preferred place for the next T2 cache.
- **Zenodo**: free, versioned, DOI, restricted access possible, about 50 GB per record. Suitable when the project publishes.
- **Avoid Git LFS** for large data. The free quota (about 1 GB storage and bandwidth) is quickly exceeded.
- Keep any one git data repository under about 1–2 GB, because GitHub warns and slows large repositories. `hscla-cache` is about 0.8 GB, so start new caches in new repositories or releases.

## 2. Inventory of research data

### 2.1 In git (`archive/euclid-ees/`, about 75 MB)

| Content | Paths |
|---|---|
| Survey products: inventory, known objects, per-observation extraction summaries, tiles, tracks, vetting, single-exposure astrometry, NISP, density | `data/*.json`, `data/tiles/` |
| Euclid file manifest (all 149 observations; S3 keys and sizes) | `data/inventory.json` |
| DECam target lists and results | `data/decam_*.json` |
| P1-574 follow-up: HSC visit list with FITS SHA-256 | `subaru/results/visits.csv`, `archive/downloads.json` |
| DES/CFHT product IDs, mask IDs, cutout checksums, query logs | `subaru/des/results/observations.csv`, `metadata_queries.json`, `subaru/validation/results/archive/query_log.json` |
| Review574 exposure list and scan results | `review574/results/` |
| Figures | `figures/`, `img/`, plus PNGs inside `subaru/` |

**Variability study (24 December 2026, about 175 MB).** [studies/2026-12-24-ees-variability](../studies/2026-12-24-ees-variability/README.md) holds
exposure-level photometry of 532 tracks, the supplied positions and magnitudes, and a [measurement cache](../studies/2026-12-24-ees-variability/cache/README.md)
that reruns the statistics without images. The cache is kept in git, in parts below 10 MB, at the project lead's request.

### 2.2 External cache: `Atlantis138/hscla-cache` (private)

- Commit `01ca995` (2026-12-11 02:52 UTC). 17 named archives, `tar.zst` split into parts of at most 40 MiB, **1 870 files, 2.96 GiB uncompressed**, about 0.8 GB compressed.
- Contents: 2020 HSC warps for all successfully fetched tiles (`warps-center20`, `core00–06`, `outer01–02`), 2019 warps, known-object control, raw archive responses, held-out-night inputs (`holdout-hsc`, `oct14-only`).
- Integrity: per-file SHA-256 in its `manifest.json`, and per-part SHA-256 in `SHA256SUMS`. Copies of both anchors are in `archive/provenance/hscla-cache/`.
- **Caveat:** the cached warps lack the VARIANCE plane (found by the review), so absolute S/N computed from them is overstated.
- Restore (needs `zstd`, Python ≥ 3.11):
  ```sh
  git clone --depth 1 https://github.com/Atlantis138/hscla-cache /path/outside/repo/hscla-cache
  cd /path/outside/repo/hscla-cache
  python3 restore.py --list
  python3 restore.py --archive oct14-only --out "$WORK/hscla"   # one group
  python3 restore.py --verify-only                               # check everything without writing
  ```
  The clone downloads about 0.8 GB. In a cloud session, clone only when the study needs the pixels.

### 2.3 Data that exists nowhere and must be re-derived

| Data | Size | How to regenerate |
|---|---|---|
| Phase 0 and Phase 1 VIS source catalogues (`pipeline/work/cat/*.npz`) | about 11 GB | `14_survey.py` (about 0.95 TB streamed download, about 12 h) |
| DECam P5 instcal cutouts (external verification, Phase 2) | about 3 GB | `ext_b_fetch.py`, `26_decam.py fetch` |
| DES / CFHT / DECam 2024–25 cutouts (Codex) | a few GB | `subaru/des/code/fetch.py` with the stored `jobs.json`. Archive responses can change |
| Review574 DES/CFHT downloads | a few GB | `review574/code/r3_des.py`, `r3_cfht.py` |
| MPC ITF snapshot (2026-12-10) | 125 MB | Re-download. It **changes with time**, so record the date |

## 3. Rules for new data

1. Every study writes `results/MANIFEST.json` listing each external input: source, query or URL, product ID, retrieval UTC time, size and SHA-256 (MD5 if the archive only gives that).
2. Large files go to `$WORK` (default `/tmp/euclid-ees-tno-work/<study-id>`), never into the repository. `.gitignore` blocks `*.fits`, `*.fz` and `work/`.
3. If a study's raw inputs cannot be re-fetched reliably, publish them as a T2 cache **before** the study's report is final, and reference its commit or release tag.
4. Public archives return different results over time. Keep the exact query log with the results, as Codex did in `query_log.json`.
5. Acknowledge every data source as its provider requires (Euclid, HSCLA, NOIRLab/DES, CADC, Legacy Surveys). The original texts are in the archived reports.
