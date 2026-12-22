"""Rebuild the frozen peak list or audit the downloaded evidence and saved results."""

from common import *
from PIL import Image
from collections import Counter


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def get(k):
    return load(R / (k + ".json"))


def select():
    with np.load(R / "surface.npz") as d:
        keep = d["valid"] & (d["score"] >= 7) & ((d["season"] >= 3).sum(0) >= 2)
        return [
            dict(
                s=float(d["s"][b]),
                t=float(d["t"][a]),
                score=float(d["score"][a, b]),
                seasons=d["season"][:, a, b].tolist(),
            )
            for a, b in np.argwhere(keep)
        ]


def manifest():
    requests = [
        q
        for f in sorted((W / "log").iterdir())
        if f.is_file() and (q := load(f))["product"].startswith("audit/")
    ]
    requests.sort(key=lambda r: r["product"])
    assert all(
        not any("auth" in k.lower() for k in j.get("headers", {})) for j in requests
    )
    dependencies = [
        old / "MANIFEST.json",
        old / "astrometry.csv",
        old / "profile.json",
        old / "fit_link.json",
        old / "recheck.json",
        prior.parent / "2026-12-11-p1574-rubin-check/results/MANIFEST.json",
        prior.parent / "2026-12-11-p1574-rubin-check/results/coverage.json",
    ]
    source = {str(p.relative_to(prior.parent)): sha(p) for p in dependencies}
    files = {
        p.name: sha(p)
        for p in sorted(R.glob("*"))
        if p.suffix in (".png", ".json", ".npz") and p.name != "MANIFEST.json"
    }
    save(
        "MANIFEST",
        dict(
            study=here.name,
            base="a54b217",
            previous=source,
            files=files,
            requests=requests,
            notice="See notice.json for three direct HTTP responses including the official service error body. Paths there are relative to WORK/audit.",
        ),
    )


def verify():
    assert __debug__
    m = get("MANIFEST")
    for rel, h in m["previous"].items():
        assert sha(prior.parent / rel) == h, rel
    for name, h in m["files"].items():
        p = R / name
        assert sha(p) == h, name
        if name.endswith(".json"):
            json.loads(p.read_text(), parse_constant=lambda s: sys.exit(s))
        if name.endswith(".png"):
            with Image.open(p) as img:
                img.verify()
    items = m["requests"]
    assert len({r["product"] for r in items}) == len(items)
    good = {r["product"] for r in items if "sha256" in r}
    for r in items:
        assert r["product"] in good or r["errors"]
    if "cache" in cmd:
        for r in items:
            if "sha256" in r:
                f = W / r["product"]
                assert f.stat().st_size == r["size"] and sha(f) == r["sha256"], f
        for r in get("notice"):
            assert sha(D / r["file"]) == r["sha256"]
    assert get("frozen") == select()
    ref = get("cross")["reference"]
    assert abs(ref["chi2"] - read("fit_link")["chi2"]) < 1.0e-5
    for k in ["HSC", "VIS"]:
        a = ref[k]
        v = np.subtract(a["observed_rate"], a["predicted_rate"])
        assert (
            abs(v @ np.linalg.solve(a["rate_cov"], v) - a["rate_test"]["chi"]) < 1.0e-5
        )
        assert a["rate_test"]["tail"] > 0.01 and a["converged"]
    assert sum(q["n"] for q in get("gaia")["target"]) == 61
    assert len(get("field")) == 288 and len(get("null_refit")) == 216
    assert all(q["converged"] for q in get("null_refit"))
    risk = get("risk")
    for i, row in enumerate(risk["checks"]):
        assert (
            abs(row["mc"] - np.sum(risk["repetitions"], axis=0)[i] / risk["N"])
            < 1.0e-10
        )
        np.testing.assert_allclose(
            row["poisson"],
            -np.expm1(-np.array(risk["density"]) * risk["area"] * row["central"]),
        )
    assert len(get("chips")) == 209
    for tag in ["control", "target", "peak"]:
        z = get("ps1_" + tag + "_test")
        assert len(z["rows"]) + z["bad"] == len(get("ps1_" + tag))
        assert z["bad"] == len(get("ps1_" + tag + "_loss"))
        assert (z["groups"]["All"]["score"] > 7) == (tag == "control")
        assert len(z["groups"]["All"]["blanks"]) == 500
        for rec in get("transfer_" + tag).values():
            assert (
                sum(rec[k] for k in ["invalid", "below7", "split_loss", "passed"])
                == 100
            )
    assert get("outer_control")["center"] > 4 and get("outer_scan")["passed"][0] == 0
    assert (
        get("recover_control")["pipeline_control"]
        and len(get("templates_target")) == 126
    )
    q = get("recover_target")
    assert (
        len(q["maxima"]) == 501
        and q["best"]["higher"] == sum(np.array(q["maxima"][1:]) >= q["best"]["z"]) == 0
    )
    assert q["pass_count"][0] == len(get("frozen")) == 3
    assert abs(q["best"]["z"] - get("conditional_target")["all"]["joint"]) < 1.0e-4
    assert sum(q["best"]["n"]) == len(get("stamps_target")["rows"]) == 101
    assert get("conditional_target")["no_59827"]["joint"] < 7
    assert len(get("conditional_target")["trials"]) == 2000
    assert (
        get("stripe_target")["groups"]["rgz"]["score"] < 7
        and get("old_test")["groups"]["All"]["score"] < 7
    )
    its = get("itf_full")["groups"]
    assert sorted(i for x in its for i in x["rows"]) == list(range(252))
    assert len(its) == 88 and all(
        x["tries"][-1]["converged"] and not x["tries"][-1]["passing"] for x in its
    )
    rubin = get("rubin")
    assert len({j["id"] for e in rubin for j in e["hits"]}) == 8
    assert all(len(q["hits"]) == 8 for q in rubin)
    print(
        "OK",
        len(m["files"]),
        "products,",
        len(good),
        "retrievals,",
        len(items) - len(good),
        "failed products. Cache checked",
        "cache" in cmd,
    )


if __name__ == "__main__":
    if "freeze" in cmd:
        save("frozen", select())
    if "snapshot" in cmd:
        manifest()
    if "verify" in cmd:
        verify()
