"""Offline evidence checks. Add the word cache to check every retained response."""

from base import *
import csv
from PIL import Image
from collections import Counter


def read(stem):
    return load(O / (stem + ".json"))


def close(a, b, tol=1e-7):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)


def verify():
    assert __debug__, "Run with Python assertions enabled"
    for f in O.glob("*.json"):
        json.loads(
            f.read_text(), parse_constant=lambda s: sys.exit(f"{f}: invalid {s}")
        )
    for f in O.glob("*.png"):
        with Image.open(f) as img:
            img.verify()
    rows = list(csv.DictReader((O / "astrometry.csv").open()))
    assert Counter(r["instrument"] for r in rows) == {"VIS": 10, "HSC": 4}
    train = read("training")
    hold = read("hold")[0]
    nights = [hold] + train
    dates = [a["id"].split("-")[0] for r in nights for a in r["frames"]]
    assert len(set(dates)) == len(dates) == 61
    assert [len(r["epochs"]) for r in nights] == [24, 24, 6, 7]
    assert all(
        a["filter"] == "HSC-r2" and a["exp"] == 150 for r in nights for a in r["frames"]
    )
    assert list(map(int, dates[:24])) == read("prediction")["visits"][1:]
    for a, b in zip(rows[10:], nights):
        close(float(a["mjd_utc"]), b["mjd"])
        close([float(a["ra_deg"]), float(a["dec_deg"])], b["psf"]["radec"])
        assert 0.6 < b["psf"]["params"][3] < 1.6 and 23.8 <= b["psf"]["mag"] <= 26.3
        assert b["scores"][0]["positive"] == len(b["frames"])
        for score in b["scores"]:
            controls = np.array(score["controls"])
            assert len(controls) == 500
            close(score["p"], (1 + (controls >= score["z"]).sum()) / 501)
    a = read("shortlist_central")
    assert len(a) == 1 and a[0]["proposal"]["minimum"] > 9
    assert read("scan_test")["tests"][0]["leads"][0]["minimum"] > 80
    z = read("fit_link")
    close(np.dot(z["z"], z["z"]), z["chi2"])
    assert z["dof"] == len(rows) * 2 - 6 and max(abs(np.array(z["z"]))) < 4
    assert np.linalg.eigvalsh(z["cov"]).min() > 0 and z["converged"]
    close(z["p"], read("profile")[43]["p"], 0.0001)
    close(z["p"], read("alternates")["baseline"]["p"], 1.0e-5)
    assert read("consistency")["integration_max_arcsec"] < 0.001
    s = read("validation")
    close(s["offset"], np.linalg.norm(hold["psf"]["params"][:2]))
    assert s["numerical_pass"] and s["mahalanobis"] < 3.44 and s["dv"] < 0.3
    assert (
        all(i["z"] > j for i, j in zip(hold["scores"], [5, 3, 3]))
        and hold["scores"][0]["p"] < 0.01
    )
    for n in ["old", "recent", "validation"]:
        visits = read("jobs_" + n)
        assert len(visits) == dict(old=26, recent=84, validation=45)[n]
        assert len({j["dateobs_center"] for j in visits}) == len(visits)
        assert not any(j["proposal"] == "2022B-926258" for j in visits)
        r = read("extension_" + n)
        assert len(r["maxima"]) == 501 and len(r["grid"]) == 1721
        assert not r["passed"]
        close(max(r["all"]), r["maxima"][0])
    assert read("extension_validation")["best_index"] == 860
    assert (
        len(read("injections")["injected"])
        == len(read("blind_inject")["injected"]["samples"])
        == 108
    )
    for tag in ["injections", "blind_inject"]:
        q = read(tag)["original"]
        if isinstance(q, dict):
            q = q["samples"]
        assert not any(r["result"] == "pass" for r in q)
    assert len(read("itf")["leads"]) == read("screen")["initial"]
    assert len(read("screen")["passing"]) == len(read("consistency")["trial_ITF"])
    manifest = read("MANIFEST")
    sources = {r["product"]: r for r in manifest["requests"]}
    assert len(sources) == len(manifest["requests"])
    assert (
        sources["de440s.bsp"]["sha256"]
        == "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2"
    )
    for r in nights:
        for f in r["frames"]:
            assert sources["corr/" + f["id"]]["size"] > 10000000
    if "cache" in cmd:
        assert (
            hashlib.sha256((W / "index.json").read_bytes()).hexdigest()
            == manifest["index_sha256"]
        )

        def check(item):
            path, r = item
            if "sha256" not in r:
                assert r["errors"]
                return
            assert (W / path).stat().st_size == r["size"], path
            with (W / path).open("rb") as f:
                assert hashlib.file_digest(f, "sha256").hexdigest() == r["sha256"], path

        list(Pool(3).map(check, sources.items()))
    print(
        "OK. 61 HSC frames, 14 orbit rows, held-out test, controls, sensitivity, extension and manifest."
    )


if __name__ == "__main__":
    verify()
