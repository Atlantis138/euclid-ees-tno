"""Write results/MANIFEST.json: HSCLA CORR frames (path, bytes, SHA-256), the hscla-cache commit and warps used for D1,
Legacy Surveys bricks, Gaia queries and the kernel.

usage: python3 manifest.py --work /tmp/euclid-ees-tno-work --cache /path/to/hscla-cache --out results/MANIFEST.json
"""
import argparse, hashlib, json, subprocess, time
from pathlib import Path


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    W = a.work
    idx = json.loads((a.out.parent / "hscla_index.json").read_text())
    corr = []
    for r in idx["visits"]:
        for h in r["hits"]:
            name = f"CORR-{r['visit']:07d}-{h['ccd']}.fits"
            f = W / "hscla/corr" / name
            corr.append(dict(url=f"{idx['base']}/{r['dir']}/HSC-R2/corr/{name}", bytes=f.stat().st_size, sha256=sha(f)))
    warps = sorted((W / "hsc/p1574holdout/oct14-only/core03").glob("warp-*.fits"))
    m = dict(
        generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        hscla_corr=dict(access="HSCLA account (proxy-injected in this environment; credentials not stored)", files=corr),
        hscla_cache=dict(repository="Atlantis138/hscla-cache (private)", commit=subprocess.check_output(
            ["git", "-C", str(a.cache), "rev-parse", "HEAD"], text=True).strip(), group="oct14-only",
            warps=[dict(file=w.name, sha256=sha(w)) for w in warps]),
        kernel=dict(file="de440s.bsp", sha256=sha(W / "codexdes/de440s.bsp")),
        legacy_surveys=dict(source="https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/",
                            bricks=sorted(q.stem for q in (W / "phot/ls").glob("*.npz"))),
        gaia_dr3=dict(source="https://gea.esac.esa.int/tap-server/tap/sync", queries=sorted(q.name for q in (W / "phot/gaia").glob("*.json"))),
        orbit_state=dict(file="$WORK/phot/nodes_state.json (written by studies/2026-12-12-p1574-photometry/code/positions.py)",
                         sha256=sha(W / "phot/nodes_state.json")),
    )
    a.out.write_text(json.dumps(m, indent=1) + "\n")
    print(len(corr), "CORR files;", len(warps), "warps")


if __name__ == "__main__":
    main()
