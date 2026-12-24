"""Write a read-only, UTC-stamped snapshot of protocol, config and code with SHA-256 sums. Local record only."""
import hashlib
import json
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

root = Path(__file__).resolve().parents[1]
tag = sys.argv[1]
d = root / "frozen" / tag
d.mkdir(parents=True)
files = [root / "protocol.md", root / "changes.md", *sorted((root / "config").glob("*")), *sorted((root / "code").glob("*.py")), *sorted((root / "code").glob("*.sh"))]
sums = {}
for f in files:
    q = d / f.relative_to(root)
    q.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(f, q)
    q.chmod(0o444)
    sums[str(f.relative_to(root))] = hashlib.sha256(f.read_bytes()).hexdigest()
pk = subprocess.run(["uv", "pip", "freeze"], capture_output=True, text=True).stdout.split()
rec = dict(tag=tag, utc=datetime.now(timezone.utc).isoformat(timespec="seconds"), python=platform.python_version(), packages=pk, sha256=sums,
           targets_measured=sorted(p.stem for p in Path("/home/user/ees_work/targets").glob("*.pkl")) if Path("/home/user/ees_work/targets").exists() else [],
           note="Local snapshot written by the analyst, not a third-party registration.")
(d / "FREEZE.json").write_text(json.dumps(rec, indent=1))
print(tag, rec["utc"], hashlib.sha256((d / "FREEZE.json").read_bytes()).hexdigest(), "targets already measured:", rec["targets_measured"])
