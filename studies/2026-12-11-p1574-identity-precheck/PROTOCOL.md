# P1-574 identity pre-check before external contact: protocol

- **Study ID:** 2026-12-11-p1574-identity-precheck
- **Frozen:** 2026-12-11 (UTC), at the commit that adds this file. No query below had been run in this session before that commit.
- **Requested by:** the owner, on 2026-12-11, before preparing a research brief for professional astronomers (`docs/OPEN_ISSUES.md` Q-01).
- **Question:** Before the project contacts professional astronomers about P1-574, is there any sign that the object is already known in any form (a designated or numbered object, or unlinked observations held by the Minor Planet Center), and which observing programmes took the archival images that the evidence relies on?
- **Already seen (disclose):**
  - Earlier identity checks: SkyBoT and the JPL Small-Body Identification API at the 2020-10-14 Subaru position (`subaru/validation/results/hsc/identity.json`), at the DES and CFHT positions (`subaru/des/code/identity.py` outputs), and the review's propagation of 9 551 MPC `Distant.txt` orbits (`review574/ZERO_TRUST_REVIEW.md`). All found nothing consistent. Those queries ran against the databases as they were at the time; this study repeats them against today's databases.
  - The Subaru 2020 visit list (`subaru/results/visits.csv`): many 150 s r2 exposures on 4 consecutive nights near the ecliptic. This is why the owner was told the programme might be a dedicated TNO search. The programme and PI have **not** been looked up.
  - The CFHT metadata files contain a `proposal_id` column. Their values for 2004 and 2017 have not been looked at in this session.
  - The MPC Isolated Tracklet File (ITF) has never been examined by the project.

## Inputs
- Orbit: the frozen 2020–2023 snapshot `archive/euclid-ees/subaru/validation/results/frozen_orbit.json` (13 symmetric states; covariance and alternatives), DE440s (sha256 in config).
- Prior results used: the epoch list of `subaru/des/results/cfht/fit-joint/refit.json` and the Euclid first-epoch time in `docs/P1-574.md` §1.
- Rules in force: G-01 to G-03 (pre-registration), G-08 (report failures), G-09 (no MPC submission: this study submits nothing), K-02 (an identification needs a good orbit **and** consistent motion), O-09 (the project claims only the 2016–2023 arc).

## Method
1. **Propagator check.** Copy `subaru/code/orbit.py` and `subaru/validation/code/frozen.py` into `code/` unchanged (with source paths and SHA-256). Reproduce the archived frozen prediction for the 2020-10-14 held-out position and two rows of `frozen_ephemerides.csv` within 0.05″. If this fails, stop and report; do not query with an unverified ephemeris.
2. **Designated and numbered objects (today's databases).** At each epoch in `config.json`, predict P1-574's position and rate with the frozen orbit, then query:
   - the JPL Small-Body Identification API (`sb_ident`), field ±0.1° around the prediction, V limit 27, two-pass;
   - SkyBoT cone search, radius 0.1°.
   Record every returned object, with its offset from the prediction and its rate.
3. **Unlinked MPC observations.** Download the current ITF. For every observation from 2003 to 2026, compute the offset from P1-574's predicted geocentric position at that time. Ground-station parallax is below 0.3″ at 43 au; observations from space-based codes are reported but flagged.
4. **Provenance.** Look up the programme (and PI where public) for the Subaru 2020-10-14…17 nights, the CFHT 2004 and 2017 exposures, and the DES 2016/2018 exposures, from the sources listed in `config.json`. This is descriptive only.

## Controls
- The propagator check (Method 1) is the control on the ephemeris.
- Each service must return a well-formed answer for a field that contains a known object. Use the archived 2020-10-14 field, where SkyBoT previously returned 2020 SY52, 2015 KS523 and 2015 DC81. If a service fails or returns an empty or malformed answer, the epoch is reported as **not checked**, never as "no object" (AGENTS.md §4).

## Decision criteria

Per epoch, a returned object **matches** if both hold:
- its position lies inside P1-574's operational uncertainty ellipse (3.44σ, with a 0.25″ site floor), widened by 30″; and
- its sky rate is within 20 % of P1-574's predicted rate, and its position angle is within 20°.

An ITF tracklet **matches** if at least one of its observations falls inside the widened ellipse, and, when the tracklet has at least two observations, its rate is within 0.5″/h and its PA within 20° of the prediction.

| Verdict | Condition |
|---|---|
| **Already known (designated)** | The same designated object matches at 2 or more epochs. |
| **Possible designated match** | A designated object matches at exactly 1 epoch. |
| **Possible MPC unlinked observations** | One or more ITF tracklets match. |
| **No known counterpart found** | No match, and every epoch and the ITF were actually checked. |
| **Incomplete** | Any epoch or the ITF could not be checked. Results for the checked parts are still reported. |

Any match is reported to the owner as a lead to follow up by hand. A match is not a confirmed identification: under K-02 that needs a good orbit and consistent motion across epochs.

## What this study will NOT claim
- It will not claim that P1-574 is real, or that it is new. "No known counterpart found" means only that today's public MPC/JPL/IMCCE products do not contain it in the forms checked. Unpublished survey catalogues and observations not yet submitted to the MPC are outside reach.
- It will not change the orbit, the evidence grades or P1-574's status.
- It submits nothing to the MPC and contacts nobody.

## Amendments
<!-- Append only. Each amendment: UTC time, what had been seen, the change, why. -->

### Amendment 1: 2026-12-11 (UTC), after the ITF step
- **Already seen:** the ITF step's output (`results/itf.json`). One tracklet, H200024 (5 observations, 2019-11-01, code T09 Subaru, g ≈ 24.4–25.4), lies 9″ from the frozen-orbit prediction and moves at 2.58″/h, PA 248°, against a predicted 2.53″/h, PA 247°. It meets the frozen criteria.
- **Change (post hoc, labelled; G-03):** also compute the nominal offsets of this tracklet from the archived 2016–2023 (project-quoted) and 2004–2023 (Codex) orbit states. Positions only, no refit (`code/posthoc_tracklet.py`). This adds no new verdict; it only tells the owner how far a longer-arc orbit puts the tracklet from the prediction.
- **Why:** the frozen 2020–2023 orbit's along-track uncertainty in 2019 is about 10″ (1σ). A longer-arc orbit makes 2019 an interpolation, which is a sharper check of whether the tracklet is consistent.
- The sb_ident/SkyBoT step was still running when this amendment was written; its output had not been seen.

### Amendment 2: 2026-12-11 (UTC), correction to the "Already seen" disclosure
- **Correction:** the disclosure said "the MPC ITF has never been examined by the project". That is wrong. Phase 0/EXT (`EXT_REPORT.md`) and Phase 1 (`PHASE1_PLAN.md`, `PHASE1_REPORT.md`) compared candidates with the ITF, but only in the Euclid window (2023-12-20 to 2024-01-10). They found 0 matching rows. No earlier work compared ITF observations from other years with P1-574's path.
- **Effect:** none on the method or the verdict. The 2019 tracklet lies outside the earlier windows, and this study's finding that the 2023 window has no match agrees with Phase 1. Found while checking the site wording after the results.
