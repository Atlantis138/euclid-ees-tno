"""Exposure-level sensitivity. Keep both original processing versions on disk."""

import post, robust, fixed
from robust import *
import shutil


def correct(version):
    d = W / ("retaining_" + version)
    d.mkdir(exist_ok=True)
    for k in ["region17", "jobs_validation", "profile", "orbits"]:
        shutil.copyfile(O / (k + ".json"), d / (k + ".json"))
    rows = load(O / "jobs_recent.json")
    pair = [q for q in rows if q["dateobs_center"].startswith("2022-06-18T09:07:59")]
    assert len(pair) == 2
    raw = []
    for q in pair:
        with fits.open(W / q["files"][0]) as hd:
            raw.append(
                [
                    q["archive_filename"],
                    hd[0].header["EXPNUM"],
                    hd[0].header["DATE-OBS"],
                ]
            )
    assert raw[0][1] == raw[1][1]
    drop = next(q for q in pair if "_" + version + "." not in q["archive_filename"])
    dump(d / "jobs_recent.json", [q for q in rows if q != drop])
    for module in [post, ex, robust, fixed]:
        module.O = d
    if not (d / "extension_recent.json").exists():
        ex.scan("recent")
    if not (d / "fixed_recent.json").exists():
        fixed.main("recent")
    if not (d / "post.json").exists():
        post.run("combine")
    robust.run()
    orig = load(d / "extension_recent.json")
    joint = load(d / "post.json")
    stress = load(d / "robust.json")
    fix = load(d / "fixed_recent.json")
    i = 939
    brief = dict(
        retained_version=version,
        raw=raw,
        removed=drop["md5sum"],
        original_family={
            k: orig[k] for k in ["best", "nominal", "passed", "best_index"]
        },
        original_maxima=orig["maxima"],
        fixed=fix,
        joint={
            k: joint[k]
            for k in [
                "n",
                "best",
                "n_control",
                "tail",
                "gate",
                "passes",
                "score",
                "seasons",
                "count",
                "coverage",
                "maxima",
                "all",
                "curves",
            ]
        },
        at939=joint["all"][i],
        positive=sum(v > 0 for v in joint["per_frame"] if v is not None),
        stress=stress,
    )
    dump(O / ("retaining_" + version + ".json"), brief)
    print(
        version,
        orig["best"]["score"],
        joint["best"],
        joint["score"],
        joint["seasons"],
        joint["count"],
        joint["tail"],
        flush=True,
    )


if __name__ == "__main__":
    correct(cmd[0])
