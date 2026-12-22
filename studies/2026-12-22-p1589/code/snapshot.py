"""Private, local copy of small time-dependent responses. No uploads."""

from base import *
import tarfile

roots = {
    "itf.txt.gz",
    "Distant.txt",
    "ObsCodes.html",
    "id",
    "hor",
    "legacy",
    "other",
    "bore",
    "heads",
    "list.html",
    "list02831.html",
}
members = ["index.json"] + [
    r["product"]
    for r in load(O / "MANIFEST.json")["requests"]
    if "sha256" in r and r["product"].split("/")[0] in roots
]
members += ["log/" + p.name for p in sorted((W / "log").iterdir())]
f = W / "p1589-records.tar.gz"
with tarfile.open(f, "w:gz", compresslevel=3) as tar:
    for name in members:
        tar.add(W / name, arcname=name)
with f.open("rb") as h:
    sha = hashlib.file_digest(h, "sha256").hexdigest()
with tarfile.open(f) as tar:
    assert tar.getnames() == members
dump(
    O / "snapshot.json",
    dict(
        filename=f.name,
        sha256=sha,
        bytes=f.stat().st_size,
        roots=sorted(roots),
        n_members=len(members),
        index_and_logs=True,
    ),
)
