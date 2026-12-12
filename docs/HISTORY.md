# Research history and phase structure

How the project developed, and how each phase depends on the ones before it. Times are UTC
and come from `archive/provenance/commit-map.tsv` (original SHAs) unless stated otherwise.
All source documents are under `archive/euclid-ees/` and are written in Chinese.

## 1. One-paragraph summary

The project searched the public **Euclid DR1 Ecliptic Euclid Survey (EES)**, 149 VIS
observations from 2023-12-23 to 2023-12-31 covering about 16 deg² near the ecliptic, for
trans-Neptunian objects. **Phase 0** rehearsed the pipeline on 10 observations. An
**external-verification** step tested the Phase 0 candidates against MPC data and DECam
images. **Phase 1** ran the frozen pipeline on the whole survey and produced 633 tracks:
21 known TNOs and 565 kept unidentified candidates. **Phase 2** tested the candidates with
DECam (the method gate failed) and NISP (valid in two magnitude bins). One candidate,
**P1-574**, was then followed up in archival Subaru, DES and CFHT images (Codex), giving a
claimed 19.3-year arc. A **zero-trust review** (Claude, completed and merged 12-11 04:00)
independently supports Subaru 2020, DES 2016–2018 (post hoc) and CFHT 2017. It does not
support the 2004 epoch, so the 19.3-year arc is not independently confirmed. The owner then
decided (R-02) that the project claims only the 2016–2023 arc.

## 2. Timeline

| When (UTC) | Phase | Event | Original commit |
|---|---|---|---|
| 2026-12-09 15:32 | Phase 0 | Plan committed before any processing | `3a2eab0` |
| 12-09 15:43 | Phase 0 | Inventory and sub-area chosen before image download (D1, D2) | `ddd17e7` |
| 12-09 16:15–17:45 | Phase 0 | Timing +9.3 s (D3); implementation details (D4); observer-acceleration model (D5); post-hoc rate limit and NISP outliers (D6) | `4698912`, `1beb17b` |
| 12-09 23:29 | Phase 0 | Report: 23 tracks (5 known, 18 candidates), all criteria met | `31c39d3` |
| 12-10 01:22 | Phase 0 | Web page | `6324e1a` |
| 12-10 01:52 | Phase 1 | Pre-registration committed before new data | `edbe97a` |
| 12-10 01:59–06:05 | Phase 1 | D7 static rule A kept (`00734a8`); D8 single-exposure validation p = 0.44 (`e29a92b`); D9 5 missing stacks (`bd10156`); D10 identification rule (`da69186`). Survey extraction and tiles 0–14 run in this window | `00734a8` … `569165c` |
| 12-10 03:35 | External verification | Plan; JD error corrected before any data (X-D7) | `f20c92d`, `4360ab2` |
| 12-10 03:45–05:25 | External verification | X-D8 to X-D12; result: DECam method gate **failed** (2/4); NISP evidence **fails** its pre-set criterion | `55fe39d` … `a1f1c10` |
| 12-10 05:30 | — | External verification merged into `main` | `b21df9c` |
| 12-10 13:23 | Phase 1 | Track list frozen (633 tracks) | `65e147b` |
| 12-10 13:40–13:55 | Phase 1 | D11: row-index bug found on known objects; list re-frozen. D12: rule 3 | `651b89e` |
| 12-10 13:59 | Phase 1 | Vetting done: 565 kept, 47 rejected | `08abf60` |
| 12-10 14:37 | Phase 1 | Single-exposure distances validated (p = 0.64); 86 at ≥ 3σ | `521713f` |
| 12-10 14:50 | Phase 1 | D13: density consistency fixes (post-reveal, no candidate verdicts changed) | `07319f4` |
| 12-10 15:17 | Phase 1 | Report and page | `dcaa2dc` |
| 12-10 15:25–15:33 | Phase 1 | `main` merged into the Phase 1 branch. After reading X D2, NISP is withdrawn as confirmation (D14) | `5976833`, `e4596a5` |
| 12-10 16:03 | Phase 1 → 2 | D15 DECam pilot: P1-574 seen at 43.09 AU (exploratory) | `bbfbca1` |
| 12-10 16:12 | Phase 2 | Plan committed before new data; target list before pixels | `5b9db20`, `73b46af` |
| 12-10 18:39 | Phase 2 | DECam: method gate **failed** (2/6); P1-195 declared an artefact post hoc (D16) | `7bf3932` |
| 12-10 18:33 | P1-574 (Codex) | Subaru HSC 2020 recovery and 2020–2023 orbit | `e29e545` |
| 12-10 18:48 → 19:16 | P1-574 (Codex) | Orbit and protocol frozen, then held-out 2020-10-14 night matched to 0.023″ | `a71e53f`, `17914a7` |
| 12-10 19:29 → 20:40 | Phase 2 | NISP re-measurement script frozen (D17 bins), then grades: B 195, C 370 | `4c7b5fa`, `6186ccb` |
| 12-10 19:40 → 20:09 | P1-574 (Codex) | DES protocol frozen, then DES 2016/2018 and CFHT 2004/2017 recoveries; 19.3-year arc | `db917a1`, `6672e04` |
| 12-11 00:13 | — | Everything merged into `main` | `9de4611` |
| 12-11 00:41–03:49 | Review574 (Claude) | Zero-trust review R1–R4: identity, orbit layering, DES and CFHT scans, Subaru re-measurement (H-A2 first run invalid: contaminated blanks) | `d2942f2` … `aafc8a4` |
| 12-11 04:00 | Review574 | H-A2 recomputed on 181 clean blanks; review report finalised and merged into `main` | `529a87d` |
| 12-11 | Migration | Migration to this repository (created as `euclid-ess-tno`, renamed `euclid-ees-tno` the same day; GitHub redirects the old URL) | this repo |
| 12-11 | Owner decision | R-02: the project claims only the 2016–2023 arc of P1-574 (O-09 active) | this repo |

Phase 2 and the Codex P1-574 work ran **in parallel** on different branches. Codex picked
P1-574 because of the D15 pilot. The Phase 2 report does not use the Codex results, and
the Codex reports do not use the Phase 2 grades.

## 3. Logical dependencies

```
Phase 0 (10 obs, rehearsal) ──► pass criteria met ──► Phase 1 pre-registration
   │                                                  (frozen Tier-1 rules = Phase 0 final)
   └─► External verification of Phase 0 candidates
          ├─ DECam gate failed (2/4) ─────────────┐
          └─ NISP blank test: 31 % false pass ────┼─► D14: NISP withdrawn as confirmation
                                                  │
Phase 1 (full survey: 633 tracks, 565 kept) ◄─────┘
   ├─► D15 DECam pilot (exploratory) ──► P1-574 singled out
   │        └─► Phase 2 plan (rules derived from the pilot + D14)
   │               ├─ A. DECam: gate failed (2/6) → no grade A
   │               ├─ B. NISP: 2 valid bins → grade B (195)
   │               └─ C. grades (B 195 / C 370)
   └─► P1-574 archival follow-up (Codex): Subaru 2020 → frozen validation 2020-10-14
            → DES 2016/2018 → CFHT 2004/2017 → orbit a ≈ 43.08 AU
                 └─► Zero-trust review (Claude): R1 identity, R2 orbit layers,
                       R3 DES/CFHT/Subaru re-scans → 2016–2023 supported, 2004 not
```

## 4. Provenance caveats in the history

- Phase 1 pre-registration times are confirmed by git (`edbe97a`, 01:52 UTC). A shallow
  clone during the migration briefly made `e424f60` look like a history gap. It was not
  one (`archive/README.md`).
- The Codex Subaru 2020 search protocol and its results share one commit (R-04). Later
  Codex protocols (`a71e53f`, `db917a1`) were committed before their results.
- The review notes that the result files carry no download timestamps, so git can only
  bound when pixels were first read.

## 5. Identifier conventions

| Pattern | Meaning |
|---|---|
| `#0`–`#22` | Phase 0 tracks (`PHASE0_REPORT.md §4`). Known objects: #0 2013 SE106, #7 2015 RR277, #10 2015 RM279, #14 2015 RN280, #20 2003 QT91 |
| `P1-nnn` | Phase 1 tracks (`data/phase1_tracks.json`). Numbers are not contiguous after vetting |
| 66202–66350 | Euclid EES observation IDs |
| P1–P5 | DECam fields of proposal 2022B-926258 (P5 = `P5_color`, the deepest) |
| D1–D17 | `DECISIONS.md`. **X-D7–X-D12**: `DECISIONS_EXT.md` (a separate series with clashing numbers) |
| G-/T-/S-/K-/N-/E-/O-/W- | New register IDs in `docs/CONSTRAINTS.md` |
| R-nn | Review items, including resolved questions and project decisions, in `docs/OPEN_ISSUES.md` |
| s, s_H | Position along the line of variations (in σ) in the review574 scans |
