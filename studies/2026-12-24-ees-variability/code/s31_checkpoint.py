"""checkpoint.json: what is finished, counted from the files on disk."""
import argparse
import json
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]
ap = argparse.ArgumentParser()
ap.add_argument("--work", type=Path, required=True)
a = ap.parse_args()
n = lambda g: sum(1 for _ in a.work.glob(g))
S = [("headers", n("headers/*.json"), 593), ("strips", n("strips/*/*.strip"), 9094), ("dev controls", n("controls/dev1/*.pkl"), 60), ("holdout controls", n("controls/hold/*.pkl"), 365), ("field stars", n("controls/fieldstars.pkl"), 1),
     ("target photometry", n("targets/*.pkl"), 532), ("matched injections", n("controls/matched/*.pkl"), 532), ("case study", n("case_P1-417.pkl"), 1), ("pixel-level variable injections", n("pixelcheck/*.pkl"), 120)]
res = [p for p in "holdout_controls.json population.json lag_summary.csv tests.pkl robustness.csv structure_function.csv selection_effect.json completeness.csv alias.csv pixelcheck_summary.json coverage.csv frame_flux.csv visit_flux.csv covariance.csv targets.csv candidates.csv p1417/case.json".split()]
out = dict(utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), steps=[dict(step=s, done=d, expected=e, complete=d >= e) for s, d, e in S], results={r: (root / "results" / r).exists() for r in res},
           freezes={p.name: json.loads((p / "FREEZE.json").read_text())["utc"] for p in sorted((root / "frozen").glob("*"))}, resume="EES_WORK=<work> ./run_all.sh  (finished pieces are skipped)")
(root / "checkpoint.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))
