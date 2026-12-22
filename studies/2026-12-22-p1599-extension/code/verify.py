"""Offline checks by default. Manifest and seal modes are for the original reduction."""

import hashlib, importlib.metadata, json, math, os, platform, re, sys
from pathlib import Path
from urllib.parse import urlsplit

D = Path(__file__).resolve().parents[1]
R = D / "results"


def read(k):
    return json.loads((R / (k + ".json")).read_text())


def write(k, a):
    (R / (k + ".json")).write_text(json.dumps(a, indent=1, allow_nan=False) + "\n")


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def manifest():
    w = Path(os.environ["WORK"])
    cache = Path(os.environ["CACHE"])
    prior = D.parent / "2026-12-22-p1599"
    requests = sorted(
        [json.loads(f.read_text()) for f in (w / "log").glob("*")],
        key=lambda r: r["product"],
    )
    for q in requests:
        assert not urlsplit(q["url"]).username and set(q["headers"]) <= {"Range"}
        assert not re.search(
            r"authorization|password|username|api_key|bearer |cookie|access_token",
            json.dumps(q),
            flags=re.I,
        )
        if q.get("sha256"):
            path = w / q["product"]
            assert path.stat().st_size == q["size"] and digest(path) == q["sha256"], q[
                "product"
            ]
    parents = json.loads((prior / "results/MANIFEST.json").read_text())
    refs = {q["product"]: q for q in parents["requests"]}
    keys = {"itf.txt.gz"} | {
        f"warp/{q}.tar"
        for q in [
            "SER",
            "SEG",
            "T+0",
            "NOV",
            "D57992RSSP_128296p1",
            "D58424GSSP_147686p0",
        ]
    }
    for q in read("inputs_ctrl"):
        keys.add(q["f"])
    for q in read("design")["imgs"] + read("plane_old"):
        keys.update(q["files"])
    for q in read("inputs_prior"):
        keys.add(q["f"])
    keys.update(
        str(f.relative_to(cache))
        for pat in ["other/20??.json", "decam/*.json"]
        for f in cache.glob(pat)
    )
    cached = {}
    for key in sorted(keys):
        cached[key] = digest(cache / key)
        assert cached[key] == refs[key]["sha256"], key
    eris = Path(
        os.environ.get("ERIS_CACHE", str(cache.parent / "p1589/audit/requests"))
    )
    for row in read("eris")["rows"]:
        assert digest(eris / "ps" / Path(row["file"]).name) == row["sha256"]
    deps = [
        prior / "results/MANIFEST.json",
        D.parent / "2026-12-22-p1589-audit/results/ps1_control_test.json",
        D.parent / "2026-12-12-p1583-link/results/noir.json",
    ]
    write(
        "MANIFEST",
        dict(
            prior="d9e86af",
            input_manifests={str(p.relative_to(D.parent)): digest(p) for p in deps},
            prior_cache=cached,
            eris="eris.json rows",
            python=platform.python_version(),
            versions={
                k: importlib.metadata.version(k)
                for k in [
                    "numpy",
                    "scipy",
                    "astropy",
                    "astropy-iers-data",
                    "jplephem",
                    "sep",
                    "matplotlib",
                    "requests",
                ]
            },
            requests=requests,
        ),
    )
    print("Checked", len(requests), "requests,", len(cached), "cached inputs")


def hashes():
    return {
        str(p.relative_to(D)): digest(p)
        for p in sorted(D.rglob("*"))
        if p.is_file()
        and p.name not in ["SHA256.json", ".gitkeep"]
        and "__pycache__" not in p.parts
    }


def check():
    assert read("SHA256") == hashes(), "Stored files differ from seal"
    r = read("MANIFEST")["requests"]
    assert len(set(q["product"] for q in r)) == len(r)
    for k in [
        "eris",
        "ctrl_direct",
        "ctrl_difference",
        "pan_result",
        "new_direct",
        "new_difference",
    ]:
        a = read(k)
        v = a["groups"]["red"]
        assert v["nblank"] >= 500
        if k in ["eris", "ctrl_direct", "ctrl_difference"]:
            assert v["score"] >= 7 and v["peak_distance"] <= 0.6
        else:
            assert v["score"] < 7
        assert all(
            sum(t["fail_joint_early_late_pass"]) == len(t["first_loss_or_pass"]) == 500
            for t in a["injections"]
        )
    for k in ["SER", "SEG", "Oct", "Nov"]:
        r0 = read("emp_" + k)
        assert max(abs(a - b) for a, b in r0["checks"]) < 1e-5
        assert len(r0["translations"]) == 500
        assert (
            abs(
                read("sub_" + k)["difference"]["all"]["score"]
                - r0["diagnostics"]["all"]["score"]
            )
            < 0.001
        )
        if k.startswith("SE"):
            assert (
                abs(
                    read("sub_" + k)["difference"]["all"]["mag"]
                    - r0["diagnostics"]["all"]["mag_proxy"]
                )
                < 0.6
            )
    assert read("emp_Nov")["injections"][1]["pass_all"] == 467
    assert (
        max(v["miss"] for v in read("plane_control"))
        < 0.6
        < min(v["miss"] for v in read("plane_control_initial"))
    )
    fresh = {v["expnum"] for v in read("cohort")["jobs"]}
    data = read("design")["imgs"] + read("plane_old")
    used = {v["expnum"] for v in data}
    assert len(fresh) == 30 and not fresh & used and len(data) == len(used)
    assert all((v["group"] == 4) == (57785 <= v["mid"] < 58150) for v in data)
    for q in read("coverage20")["claims"]:
        assert q["valid"] == 0
    updated = read("checkcal")
    assert updated["catalog"] == [50000, 67796]
    assert updated["new"]["expnum"] == [
        r["expnum"] for r in read("new_direct")["rows"] if r["band"] in "riz"
    ]
    assert updated["prior"]["expnum"] == [
        r["expnum"]
        for r in read("dec_prior")
        if r["source"] != "late" and r["expnum"] in read("stats_prior")["expnum"]
    ]
    assert read("reverse")["old"]["fixed"][0]["score"] < 5
    peak = read("joint")["joint"]
    assert peak["ntied"] == 1 and peak["n_valid"] == 1536092
    assert peak["score"] >= 7 and min(peak["subscores"].values()) >= 3
    assert len(peak["peaks"]) == 500 and max(peak["peaks"]) < peak["score"]
    h = read("heldout")["joint"]
    assert (
        abs(math.hypot(*h["hsc_CminusO"]) - h["hsc_miss"]) < 1e-8
        and h["hsc_miss"] < 0.086
    )
    assert abs(peak["a"] - h["elements"][0]) < 1e-6
    assert read("stability")["full"]["selected"] == [peak["id"]]
    for k in ["jack", "boot"]:
        t = read("stability")[k]
        assert sum(x < 1 for x in t["miss"]) == t["within1"]
    dq = read("quality")
    assert dq["new"]["flagged"] == [178089, 271484]
    assert (
        not dq["prior"]["missing"] and dq["prior"]["stats"]["diff"]["all"]["n"] == 120
    )
    assert (
        dq["joint"]["stats"]["held"]["n"] == 10
        and dq["joint"]["stats"]["train"]["n"] == 111
    )
    assert len(dq["joint"]["checks"]) == peak["coverage"] + h["held2017"]["n"]
    assert all(q["status"] != "unverified" for q in dq["joint"]["checks"])
    itf = read("itfcheck")
    assert (
        itf["within60"] == 0
        and sum(itf["counts"].values()) == 2 * itf["counts"]["total"]
    )
    print(
        "OK",
        len(hashes()),
        "sealed files,",
        len(r),
        "logged products,",
        len(used),
        "distinct grid exposures",
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["manifest"]:
        manifest()
    elif sys.argv[1:] == ["seal"]:
        write("SHA256", hashes())
    elif len(sys.argv) == 1:
        check()
    else:
        raise SystemExit("Use verify.py [manifest|seal]")
