# Working on the Euclid EES TNO search

Work independently within the requested scope. Follow promising leads, look for
counterexamples and explain what would change your assessment. A request to edit
documentation or check a citation does not authorise a new scientific investigation.

## Choose the work by the question

| Request | What you can do | What to record |
|---|---|---|
| Review documents or existing results | Trace claims to sources, check counts, reconcile wording and repair links. | Cite the source of material corrections. A documentation review needs no study directory. |
| Reproduce or debug | Reproduce the original calculation, isolate errors, test a correction and assess its impact. | Record the original behaviour, fix, checks and affected results. Keep the original outputs intact. |
| Explore an authorised question | Compare methods, inspect anomalies, pursue alternative explanations and change direction as evidence develops. | Keep a reproducible note on inputs, choices, negative results and limitations. Identify choices made after inspection. |
| Test a prediction or evaluate a new selection rule on independent data | Commit the protocol and configuration before accessing the test data. Keep the evaluation separate from development. | Report the original test, deviations and follow-up analyses separately. See [study guidance](studies/README.md). |

A task can change character. For example, diagnose a photometric discrepancy on
existing images freely within scope. Before testing the resulting correction on
withheld exposures, specify the test. If those exposures have already informed the
correction, disclose that dependence and keep the comparison exploratory.

## Decisions and evidence

- Resolve technical questions from evidence. Document a material correction and its impact where the result is used. Track unresolved issues in [Open questions](docs/OPEN_ISSUES.md). Continue independent work while a decision is pending.
- Distinguish the detection of a moving source, its association across epochs, the quality of an orbit, catalogue identity and MPC status. Use plain language in summaries and evidence labels for key claims in formal reports. Check [current assessments](docs/STATUS.md) before changing scientific wording.
- Within an authorised study, update the evidence assessment when warranted and cite the study. Bring changes to an adopted orbit, official catalogue, project identification or discovery claim to Wenhan Peng for a decision. Keep the existing adopted result visible until then.
- Obtain explicit approval for a new research objective, commitments beyond the agreed resources, external correspondence, MPC submission or publication of new results. This repository is public. Check the intended audience before pushing, including automatic Pages deployment. Keep private correspondence and credentials out of Git.

## Research record

- Preserve archived material, completed reports, original data, registered protocols and sent briefs with their supplements. Use a linked correction or follow-up for completed work. Append dated amendments to an active protocol. Honour each study’s original criteria.
- Report uncertainty, null results, failed controls and missing coverage. Distinguish a failed query from an empty result. Never substitute simulated values for missing observations.
- Consult the relevant sections of [the register](docs/CONSTRAINTS.md) for the instrument or method in use. Preserve existing identifiers and paths. Record durable changes with scope, rationale and source.
- Keep new studies under `studies/YYYY-MM-DD-name/`. Use [data notes](docs/DATA.md) and [reproduction instructions](docs/REPRODUCIBILITY.md) for storage and execution. Never run archived scripts in place. Copy them to `$WORK` (default `/tmp/euclid-ees-tno-work`).

## Scientific checks for the relevant analysis

- Use Horizons observer `500@-680`, VIS start + EXPTIME/2 + 9.3 s and HSC `DATE-AVG` in TAI. Model observer acceleration (k = C/Δ) with the Sun direction in GCRS.
- Check both orbit quality and epoch motion (K-02). Recompute rates from positions for the epoch of interest. The rates in `known.json` refer to a different epoch.
- Validate automated vetting on known objects first. NISP photometry alone cannot establish motion. Heavy-tailed blank distributions preclude converting peak S/N directly into a global false-alarm probability.

## Practical checks

- Use English for repository content and imperative commit subjects. Reply to Wenhan in Chinese. Keep English and Chinese pages in sync. The website summarises documented results. Use `tools/build_site_data.py` for derived site data.
- Before each commit, run `python3 tools/verify_archive.py` and require a pass. Check the diff and test affected outputs. Keep registration and results in separate commits. Save checkpoints for long jobs on the assigned branch within publication permissions.
- For history audits, check `git rev-parse --is-shallow-repository` and fetch missing history before drawing conclusions. Keep translations under `archive/translations/` with the source and SHA-256.
- Stream large downloads in batches (aim for a working set under 30 GB). Retry transient errors with backoff and log gaps. Restore the HSC cache outside the repository only when needed. Read credentials from the environment.
