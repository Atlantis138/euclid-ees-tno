from eph import *
import os, tarfile, io, time, concurrent.futures as cf
from astropy.io import fits


def get(j):
    name, ra, de, filt, semi, ssp = j
    path = Path("/tmp/hsc583") / (name + filt)
    path.mkdir(parents=True, exist_ok=True)
    host = (
        "hsc-release.mtk.nao.ac.jp/das_cutout/pdr3"
        if ssp
        else "hscla.mtk.nao.ac.jp/das_cutout/la2020"
    )
    auth = tuple(
        os.environ[("HSCSSP" if ssp else "HSCLA") + "_" + k]
        for k in ["USERNAME", "PASSWORD"]
    )
    for n in range(3):
        try:
            r = requests.get(
                "https://" + host + "/cgi-bin/cutout",
                auth=auth,
                params=dict(
                    ra=f"{ra}deg",
                    dec=f"{de}deg",
                    sw=f"{semi}arcsec",
                    sh=f"{semi}arcsec",
                    type="warp",
                    filter="HSC-" + filt,
                    rerun="pdr3_wide" if ssp else "la2020",
                    image="true",
                    mask="true",
                    variance="true",
                ),
                timeout=130,
            )
            print(name, filt, r.status_code, len(r.content), flush=True)
            if r.status_code == 404:
                return
            r.raise_for_status()
            with tarfile.open(fileobj=io.BytesIO(r.content)) as tar:
                for m in tar:
                    if m.name.endswith(".fits"):
                        (path / Path(m.name).name).write_bytes(
                            tar.extractfile(m).read()
                        )
            return
        except Exception as ex:
            print(type(ex), flush=True)
            time.sleep(3**n)


if __name__ == "__main__":
    T = load()
    jobs = [
        ("itf", 7.9007, 0.78075, "Z", 20, True),
        ("exact", 7.9007, 0.78665, "Z", 20, True),
    ]
    for d in [58779.33, 59137.45]:
        for i in [0, 12, 24, 36, 48, 60, 69]:
            x, y = T(d)[i]
            jobs.append(
                (
                    str(int(d)) + "_" + str(i),
                    x,
                    y,
                    "R" if d > 59000 else "Z",
                    15,
                    d < 59000,
                )
            )
    json.dump(jobs, open("results/hscjobs.json", "w"))
    list(cf.ThreadPoolExecutor(3).map(get, jobs))
