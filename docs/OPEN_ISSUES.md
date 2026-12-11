# Open issues

Two kinds of item:

- **R-nn: needs the owner's review.** These are conflicts or ambiguities found while
  reorganising the record. The migration did **not** resolve them. Each one lists the
  options; none has been chosen.
- **Q-nn: open scientific or operational questions.** Future work.

## R. Items for owner review

| ID | Issue | Evidence | Options (no choice made) |
|---|---|---|---|
| R-01 | *Resolved during migration, kept for the record.* A shallow clone made Phase 1 look like it had no git history before 10:16 UTC. The full history confirms the stated pre-registration times (`edbe97a` 01:52 UTC). | `archive/README.md` | No action. |
| **R-02** | *Decided by the owner on 2026-12-11.* **How long is P1-574's reliable arc?** Codex's DES/CFHT report calls 2004–2023 (19.3 yr) the "final reliable arc" (最终可靠观测弧). The review finds the 2004 CFHT detection insufficient (blank p ≈ 0.08) and recommends 2016–2023 (about 7 yr). | `P1-574.md §2–4`; `ZERO_TRUST_REVIEW.md` | **Decision: (a).** The project claims only the 2016–2023 arc and quotes its fit (a = 43.077 ± 0.006 AU, e = 0.0377 ± 0.0001, i = 0.506°). The 2004–2023 fit stays on record as Codex's result, not as a project claim. Testing 2004 again remains open as Q-03. Recorded as O-09. |
| **R-03** | **P1-574 DES photometry disagrees.** Codex's DES measurements give r ≈ 23.4–23.8. The review's estimate on the same orbit is r ≈ 24.7–25.0 (±0.3). Other epochs give r ≈ 24.2–24.4. | `des/REPORT.md` "未检出的约束"; `ZERO_TRUST_REVIEW.md` | Needs a forced-photometry study with a common calibration. |
| **R-04** | **The Subaru 2020 recovery was not demonstrably pre-registered.** `SEARCH_PROTOCOL.md` and its results share commit `e29e545` (review R0). Later protocols were frozen properly. | `review574` R0 | (a) Weight the 2020-10-14 held-out test (frozen) as the primary Subaru evidence. (b) Rerun the 15–17 Oct search under a newly frozen protocol. |
| **R-05** | **P1-195 is still in the 565.** D16 says P1-195 was "removed from the candidate list and not counted". `data/phase2.json` still grades it (C, DECam "假象"), and B + C = 565. Phase 1's 565 and the density were not changed. | D16; `data/phase2.json` | (a) The official list becomes 564 kept + 1 artefact, and Phase 1 counts stay as historical. (b) Keep 565 and annotate P1-195. In either case, the post-hoc visual removal stays labelled as post hoc. |
| **R-06** | **How should the completed review's verdicts enter the project status?** The review (merged at `529a87d`) concludes: Subaru 2020 is "strong support in substance" but formally only "weak support / support (post hoc)"; DES 2016–18 is weak support (post hoc); CFHT 2017 is supported; CFHT 2004 has insufficient evidence; CFHT 2003 is not supported. Its post-hoc H-A2 blank cut (perpendicular offset ≥ 3″) was set after seeing the result, although the review shows that any threshold from 1″ to 3″ gives the same conclusion. | `ZERO_TRUST_REVIEW.md`; O-07, O-08 | (a) Record the formal (frozen/post-hoc) grades as the official ones and quote the substantive judgement as commentary (this is how `P1-574.md` currently does it). (b) Pre-register a confirmatory Subaru test with clean blanks. |
| **R-07** | **DECam 2024 is described differently.** The validation report calls it a "weak 2024 candidate, extended residual, not used". The DES report calls it "independent supporting evidence kept in the archive". Both keep it out of the orbit. | `validation/REPORT.md`; `des/REPORT.md` | Agree on one description (suggested: "held out, unresolved"). |
| **R-08** | **CFHT 2010 non-detection is in tension.** Five i-band images, nominal depth r ≈ 24.6–24.8, and no source. The zero point came only from headers. It is not treated as an exclusion. | `des/REPORT.md` | Decide whether this needs a dedicated calibration study. |
| **R-09** | **Agent attribution.** The Codex commits carry the owner's git identity. The review calls the author "Codex". | `commit-map.tsv` | Confirm that the attribution in `HISTORY.md` is right. |
| **R-10** | **Orbital elements in the review's orbit file.** `review574/ZERO_TRUST_REVIEW.md` quotes a = 43.081 AU, e = 0.0377 for the fit to all claimed positions (χ² 19.9/44). The stored elements for that fit in `review574/results/r2_orbit.json` are a = 42.749 AU, e = 0.0404. The χ² values agree, so this is probably a different element convention (e.g. heliocentric osculating vs the convention of the Codex fits), but it is not documented. Found while building the site; nothing was recomputed. | `ZERO_TRUST_REVIEW.md` R2; `r2_orbit.json` | Document the convention before quoting review elements. |
| **R-11** | **Which 2016–2023 fit to quote.** The R-02 decision quotes Codex's 2016–2023 fit (Euclid 2023, Subaru 2020, DES 2016/2018). It leaves out CFHT 2017, the one pre-2020 epoch supported by both analyses. The review fitted the same span with CFHT 2017 and without 2004 (`r2_orbit.json`, test "leave out 2004", χ² 16.17/38), but its elements need R-10 resolved first. | R-02; O-09 | (a) Keep the current quote. (b) Quote a 2016–2023 fit that includes CFHT 2017, after R-10. |

## Q. Open scientific and operational questions

| ID | Question | Pointer |
|---|---|---|
| Q-01 | **MPC submission policy.** The Phase 1 report suggests (c) contacting the Euclid SSO working group, then (a) submitting a well-measured subset in ADES with the Euclid observatory code. Nothing has been decided. | `PHASE1_REPORT.md §7.1`; G-09 |
| Q-02 | The review identified the weakest links: the static-source subtraction in its own pipeline (heavy-tailed blanks), and the missing VARIANCE plane in the HSCLA cache (absolute S/N overstated). Rebuilding the cache with the variance planes would allow calibrated S/N. | `ZERO_TRUST_REVIEW.md` R3 Subaru |
| Q-03 | Independent pre-registered test of the CFHT 2004 epoch, and photometric consistency of P1-574 across epochs. | R-02, R-03 |
| Q-04 | 2021 Subaru coverage of P1-574 (SMOKA returned HTTP 503; HSCLA2020 ends in 2020). | `validation/REPORT.md` |
| Q-05 | Deeper DECam or Rubin data from 2024 onward for B-grade and DECam-"rediscovered" candidates, P1-583 in particular. Predictions are uncertain because the distances are only ±25 %. | `PHASE2_REPORT.md §4.3` |
| Q-06 | Next DECam method gate: pre-register leaving blended known objects out of the denominator, and VIS→r colour handling. | E-09 |
| Q-07 | Pipeline rerun improvements: static rule B, fakes passed through the wrel and spike cuts, the 5 missing stacks rebuilt from DET. Also measure the spike-loss efficiency so the density can be corrected for it. | S-18 |
| Q-08 | Surface-density paper: check the VIS→R conversion with NISP colours, and measure spike losses. | `PHASE1_REPORT.md §7.3` |
| Q-09 | Phase 0 candidate #1 is possibly 2021 AN28 (very weak). #12 and #15 share an unexplained motion vector. | `EXT_REPORT.md` |
| Q-10 | NISP's background floor of about 5 %: static-source subtraction would be needed to lower it. | `PHASE2_REPORT.md §4.2` |
| Q-11 | Phase 1 source catalogues (about 11 GB) were never preserved. Any re-analysis of the Phase 1 search needs the extraction re-run (about 0.95 TB download, ≈ 12 h). | `docs/DATA.md` |
