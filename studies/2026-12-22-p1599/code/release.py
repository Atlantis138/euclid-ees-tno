"""Drop only this run's large disposable survey tiles after analysis and checksum verification."""

from base import *

for name in cmd:
    assert name in ["T+1", "T-1", "T+2", "T-2", "T+3", "T-3", "T+4", "T-4"]
    key = "warp/" + name + ".tar"
    path = W / key
    assert path.parent.resolve() == W.resolve() / "warp" and not path.is_symlink()
    record = load(W / "log" / hashlib.sha256(key.encode()).hexdigest())
    for prep in ["", "fits", "phot", "search", "null"]:
        load(O / (prep + name + ".json"))
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == record["sha256"]
    if path.stat().st_size == record["size"]:
        path.unlink()
