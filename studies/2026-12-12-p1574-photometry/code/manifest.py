"""Write results/MANIFEST.json: every external input with source, product ID, size and SHA-256.

usage: python3 manifest.py --work /tmp/euclid-ees-tno-work --out results/MANIFEST.json
"""
import argparse, hashlib, json, time
from pathlib import Path


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def files(d, pattern, source, note):
    out = []
    for p in sorted(Path(d).glob(pattern)):
        q = p.resolve()
        out.append(dict(file=p.name, product_md5=p.stem.split("_", 1)[-1].replace(".fits", ""), bytes=q.stat().st_size,
                        sha256=sha(q), retrieved_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(q.stat().st_mtime)),
                        source=source, note=note))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    W = a.work
    noir = "https://astroarchive.noirlab.edu/api/retrieve/<md5>/?hdus=0,<ccd hdus>"
    m = dict(
        generated_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        kernel=dict(file="de440s.bsp", url="https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
                    sha256=sha(W / "codexdes/de440s.bsp")),
        des_review_ccds=files(W / "r3des", "*_*.fits", noir,
                              "CCD HDUs listed in archive/euclid-ees/review574/results/r3_des_exposures.json (fetched with a copy of r3_des.py fetch); "
                              "partial-HDU files, so the archive MD5 refers to the full product"),
        des_full_exposure=[dict(f, md5_verified=True) for f in files(W / "extra", "full_*.fits.fz",
                           "https://astroarchive.noirlab.edu/api/retrieve/<md5>/", "full product; MD5 checked against the archive ID")],
        codex_des_crops=json.loads((W / "codexdes/downloads_2016.json").read_text()) + json.loads((W / "codexdes/downloads_2018.json").read_text()),
        decam_reference_ccds=files(W / "decam_ref", "*_*.fits", noir, "single CCD per exposure (code/fetch_decam.py)"),
        legacy_surveys=dict(source="https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr10/south/tractor/",
                            bricks=sorted(p.stem for p in (W / "phot/ls").glob("*.npz")),
                            bricks_index_sha256=sha(W / "phot/ls/survey-bricks.fits.gz")),
        gaia_dr3=dict(source="https://gea.esac.esa.int/tap-server/tap/sync", queries=sorted(p.name for p in (W / "phot/gaia").glob("*.json"))),
    )
    a.out.write_text(json.dumps(m, indent=1) + "\n")
    print({k: len(v) if isinstance(v, list) else "" for k, v in m.items()})


if __name__ == "__main__":
    main()
