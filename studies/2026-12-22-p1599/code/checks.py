"""Verify committed evidence without archive service credentials. 'raw' additionally audits local scratch."""

from base import *
from collections import Counter
from importlib.metadata import version
import re


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def required():
    q = load(O / "scorecard.json")
    assert q["n_grid"] == 1786 and len(q["tiles"]) == 9
    assert [(t["key"], t["clean"]) for t in q["tiles"] if t["clean"]] == [
        ("T+0", [[0, 69]])
    ]
    assert load(O / "audit.json")["n_used"] == 10
    assert load(O / "fitsT+0.json")[0]["id"] == "T+0_69"
    assert load(O / "windowNOV.json")["window"]["gate"] is False
    assert load(O / "earlytest.json")["coverage"][0] == 0
    assert not load(O / "extension_recent.json")["passed"]
    assert load(O / "extension_validation.json")["best_index"] == 860
    assert len(load(O / "post.json")["grid"]) == 1721
    for label in ["v1", "yse"]:
        v = load(O / ("retaining_" + label + ".json"))
        assert v["raw"][0][1] == v["raw"][1][1] == 1107486
        assert v["joint"]["best"] == 939 and sum(v["joint"]["count"]) == 97
        assert v["positive"] == 77 and not v["joint"]["passes"]
        assert max(v["joint"]["maxima"][1:]) < v["joint"]["score"] < 7
    assert not load(O / "sparetest.json")["passed"]
    assert len(set(load(O / "season_centers.json")["All retained"]["ids"])) == 115
    assert all(x["converged"] for x in load(O / "offsetfit.json")["fits"].values())
    for m in load(O / "integration.json"):
        assert np.max(np.abs(m["integrator_arcsec"])) < 0.0001
    for k, v in load(O / "orbits.json").items():
        assert v["converged"] and np.linalg.eigvalsh(v["cov"]).min() > 0
        assert abs(np.sum(np.square(v["z"])) - v["chi2"]) < 1e-5
    for path in O.rglob("*"):
        if path.is_file() and (
            path.suffix == ".json" or path.parent.name in ["extra", "early"]
        ):
            load(path)
    for f in ["REPORT.md", "REPRODUCE.md", "PROTOCOL.md"]:
        for link in re.findall(r"\]\(([^)]+)\)", (root / f).read_text()):
            if "://" not in link:
                assert (root / link.split("#")[0]).exists(), link


def raw():
    entries = load(O / "MANIFEST.json")["requests"]
    count = Counter()
    by_host = Counter()
    total = 0
    for rec in entries:
        if not rec.get("sha256"):
            assert rec["errors"]
            count["unresolved"] += 1
            continue
        p = W / rec["product"]
        total += rec["size"]
        if rec.get("reused"):
            count["reused"] += 1
        if rec.get("errors"):
            count["eventual_success"] += 1
        if not p.exists():
            assert (
                re.fullmatch(r"warp/T[+-][1-4]\.tar", rec["product"])
                and load(O / ("null" + p.stem + ".json")) is not None
            )
            count["released"] += 1
            continue
        assert p.stat().st_size == rec["size"] and sha(p) == rec["sha256"], p
        count["verified_present"] += 1
    aux = [
        P / "results/noir.json",
        root.parent / "2026-12-22-p1589/results/aux_jobs.json",
        root.parent / "2026-12-22-p1589/results/bores.json",
        root.parents[1] / "brief/supplement/itf_H200024.txt",
    ] + [P / "code" / q for q in ["orbit.py", "el.py", "chip.py"]]
    z = dict(
        products=len(entries),
        bytes_including_reuse=total,
        counts=count,
        dependencies={str(p.relative_to(root.parents[1])): sha(p) for p in aux},
        versions={
            q: version(q)
            for q in [
                "astropy",
                "numpy",
                "scipy",
                "matplotlib",
                "requests",
                "jplephem",
                "sep",
            ]
        },
    )
    print(z["products"], z["counts"], flush=True)
    dump(O / "checks.json", z)


def bundle_hash():
    return {
        str(p.relative_to(root)): sha(p)
        for u in ["code", "config", "results"]
        for p in sorted((root / u).rglob("*"))
        if p.is_file()
        and "__pycache__" not in p.parts
        and p.name not in (".gitkeep", "hashes.json")
    }


if __name__ == "__main__":
    if "raw" in cmd:
        raw()
    else:
        required()
        if "seal" in cmd:
            dump(O / "hashes.json", bundle_hash())
        assert load(O / "hashes.json") == bundle_hash()
        print("Science and file checks passed")
