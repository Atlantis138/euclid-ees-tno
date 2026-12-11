# Reproducibility and environment

## 1. Software

| Component | Version / note |
|---|---|
| Python | 3.12 was pinned by the Codex Subaru work. 3.11 or newer is needed for `hscla-cache/restore.py`. The Phase 0–2 runs recorded astropy 8, photutils 3.1, astroquery 0.4.12 and sep 1.4.1 (`PHASE0_PLAN.md §1`) |
| Core packages | `env/requirements.txt` (union of what the archived code imports; minimum versions) |
| Pinned set used for P1-574 | `env/requirements-p1574-pinned.txt` (copied from `archive/euclid-ees/subaru/code/requirements.txt`) |
| Review574 extra | `rebound` (IAS15 integrator) |
| System tools | `zstd` (cache restore), `git`, `curl` |
| Ephemeris | JPL DE440s, sha256 `c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2` |

Setup:

```sh
python3 -m venv .venv && . .venv/bin/activate
pip install -r env/requirements.txt          # for P1-574 work: -r env/requirements-p1574-pinned.txt
export OPENBLAS_NUM_THREADS=1
export WORK=/tmp/euclid-ess-tno-work          # large files live here, never in the repo
```

## 2. Network hosts used by the code

Cloud environments need these hosts on their allowlist (taken from the archived code):
`nasa-irsa-euclid-dr1.s3.amazonaws.com`, `eas.esac.esa.int`, `gea.esac.esa.int`,
`ssd.jpl.nasa.gov`, `ssd-api.jpl.nasa.gov`, `ssp.imcce.fr`, `astroarchive.noirlab.edu`,
`datalab.noirlab.edu`, `www.legacysurvey.org`, `portal.nersc.gov`,
`ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca`, `hscla.mtk.nao.ac.jp`, `minorplanetcenter.net`
(MPC files), `github.com` (caches).

Credentials (environment variables only, G-12): `HSCLA_USERNAME`, `HSCLA_PASSWORD`.

## 3. Running archived code

**Never run archived scripts in place.** They write into `../data/`, `results/` and `work/`
relative to themselves, which would modify the read-only archive.

```sh
mkdir -p "$WORK/replay" && cp -r archive/euclid-ees "$WORK/replay/"
cd "$WORK/replay/euclid-ees/pipeline" && python3 22_report.py    # example
```

- Per-phase reproduction instructions (Chinese): `pipeline/README.md`, `subaru/REPRODUCE.md`, `subaru/validation/REPRODUCE.md`, `subaru/des/REPRODUCE.md`.
- Some scripts have environment-variable switches that select **non-default rules**, for example `DECAM_RULE=D16` (a post-hoc sensitivity run) and `R3RULE=FROZEN|A1`. The defaults are the rules of record.
- `review574/code/r3_des.py` defaults `R3WORK` to a dead scratch path. Set `R3WORK` explicitly.
- Network archives change over time. Compare a re-run with the stored manifests and query logs before you interpret any difference.

## 4. Verification commands

```sh
python3 tools/verify_archive.py           # archive byte-integrity against archive/SHA256SUMS
git log --follow archive/euclid-ees/DECISIONS.md   # original history is preserved
```

## 5. Conventions for new code (in `studies/`)

- English names, comments and commit messages. Scripts take `--work` and `--out` arguments and do not hard-code paths.
- Fix random seeds and record them in the protocol. The archived seeds are 20261210–20261218.
- Every script that produces a reported number writes it to a JSON file in `results/`. Reports quote those files.
- Time scale stated explicitly (UTC/TAI/TDB). Exposure mid-times follow `docs/CONSTRAINTS.md` T-02, T-09, T-10.
