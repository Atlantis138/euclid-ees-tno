# Research studies

Choose the record that lets another researcher understand and reproduce the work.
For the scope of an assignment and decisions about release, see [AGENTS.md](../AGENTS.md).

## Exploration and technical checks

A source check or routine software test can live in the change description. For a
substantive investigation use `studies/YYYY-MM-DD-short-name/`. Start with
[the report outline](_template/REPORT.md) and use the relevant sections. No advance
protocol is required for exploration or a faithful reproduction.

- **Exploration.** State the question, inputs and prior knowledge. Track the variants tried, what prompted each change and which alternatives failed. Describe how selection affects the result.
- **Reproduction.** Identify the reference version, inputs and expected agreement. Reproduce the original behaviour before testing a fix where possible. Compare outputs and list affected conclusions or remaining discrepancies.
- **Example.** Checking whether two stored orbits use different reference frames is a technical question. Choosing the frame that minimises residuals after inspecting the data is an exploratory choice. Testing that choice on an untouched epoch is a separate prediction test.

## Confirmatory studies

1. Copy [the template](_template/). Define the test sample, selection function, controls, statistic, thresholds, stopping rule and handling of failed controls. Identify what informed development and what remains unseen.
2. Commit `PROTOCOL.md` and `config/` before retrieving or inspecting the evaluation data. Record the commit in the report. For a blind survey also commit the candidate list before inspecting unidentified sources.
3. Run the specified analysis. Append dated amendments with the reason, prior access and affected tests. Preserve the original criteria and report their outcome, including an inconclusive or unexecutable test.
4. Assess post-hoc results separately. Explain the choices tried, multiplicity, dependencies and sensitivity to alternatives. A second reduction of the same exposures can check the implementation but shares the underlying observations. A new commit cannot restore blindness to inspected data.
5. Use independent data or an untouched holdout for a fresh confirmatory test. Follow any grading limits in the applicable protocol. See [G-01–G-04](../docs/CONSTRAINTS.md).

## Reproducible outputs

Keep scripts in `code/`, parameters, seeds and input lists in `config/`, and small
tables, plots and an input manifest in `results/`. Record source paths, versions,
checksums and commands. Use `--work` and `--out` for portable paths. Store large
files in `$WORK` or an external cache. Copy archived scripts before execution and
record their path and migrated commit.

Link the report from [STATUS](../docs/STATUS.md) if it changes the evidence.
Update [open questions](../docs/OPEN_ISSUES.md) when an issue advances and the
[register](../docs/CONSTRAINTS.md) when a reusable rule changes. Preserve the
original assessments of completed studies. Check release permissions before pushing.
