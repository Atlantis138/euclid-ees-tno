from refit import *
import glob, hashlib, platform, importlib.metadata

a = {}
for sig in [0.15, 0.45, 1e5]:
    grid = np.load("results/grid" + str(sig) + ".npz")
    r = grid["rv"]
    k = np.argmin(abs(r))
    aa = model(
        "583",
        False,
        None,
        Path("results"),
        decam_floor=np.sqrt(sig**2 - 0.103**2),
        rv_grid=[0],
    )[0][0]
    a[str(sig)] = dict(
        n=len(r),
        sample_kms=[r.min() * 1731.457, r.max() * 1731.457],
        zero_distance=aa[1][-1],
        sigma=np.sqrt(aa[2][-1, -1]),
        chi2=aa[4],
        zero_el=elements(aa[3], t0).tolist(),
        zero_Decam_residual_arcsec=aa[6][-1].tolist(),
    )
json.dump(a, open("results/summary.json", "w"), indent=1)
files = {}
for pat in [
    "de440s.bsp",
    "itf.gz",
    "Distant.txt",
    "gaia*.csv",
    "noir20??",
    "HSC*.csv",
    "MegaPrime*.csv",
    "*visits.db",
    "p5/*.fits",
    "p5/*.ls",
    "hsc583/*/*.fits",
    "25139*p.fits",
    "p583/*.full?",
]:
    for f in Path("/tmp").glob(pat):
        with f.open("rb") as s:
            files[str(f.relative_to("/tmp"))] = [
                f.stat().st_size,
                hashlib.file_digest(s, "sha256").hexdigest(),
            ]
json.dump(
    dict(
        bytes_sha256=files,
        python=platform.python_version(),
        versions={
            k: importlib.metadata.version(k)
            for k in [
                "astropy",
                "numpy",
                "scipy",
                "sep",
                "requests",
                "matplotlib",
                "jplephem",
            ]
        },
    ),
    open("results/MANIFEST.json", "w"),
    indent=1,
)
