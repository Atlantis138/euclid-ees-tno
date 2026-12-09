"""S4: download VIS stacks (STK, WGT, PSF) of the phase-0 subset with parallel
HTTP range requests. Idempotent: a finished file has a .done marker next to it.

usage: python3 euclid-ees/pipeline/03_download.py [obs ...]   (default: whole subset, in time order)
       python3 euclid-ees/pipeline/03_download.py --keep N    (stop while N downloaded-but-unextracted obs exist)
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

from common import WORK, get, load, log, s3_url

CHUNK = 64 * 2 ** 20
STREAMS = 8


def fetch(url, dest, size):
    if os.path.exists(dest + ".done"):
        return 0.0
    t0 = time.time()
    fd = os.open(dest, os.O_RDWR | os.O_CREAT)
    os.ftruncate(fd, size)

    def part(off):
        end = min(off + CHUNK, size) - 1
        for k in range(6):
            try:
                b = get(url, headers={"Range": f"bytes={off}-{end}"}, timeout=600)
                if len(b) != end - off + 1:
                    raise IOError(f"short read {len(b)}")
                os.pwrite(fd, b, off)
                return
            except Exception as e:  # noqa: BLE001
                log("retry", os.path.basename(dest), off, e)
                time.sleep(5 * 2 ** k)
        raise RuntimeError(f"chunk {off} of {url} failed")

    with ThreadPoolExecutor(STREAMS) as ex:
        list(ex.map(part, range(0, size, CHUNK)))
    os.close(fd)
    open(dest + ".done", "w").close()
    dt = time.time() - t0
    log(f"{os.path.basename(dest)[:40]} {size / 1e9:.2f} GB in {dt:.0f} s = {size / dt / 1e6:.0f} MB/s")
    return dt


def obs_dir(oid):
    d = os.path.join(WORK, "stk", oid)
    os.makedirs(d, exist_ok=True)
    return d


def download_obs(o):
    d = obs_dir(o["id"])
    for kind in ("psf", "stk", "wgt"):
        for name, size in o[kind]:
            fetch(s3_url(o["id"], name), os.path.join(d, kind.upper() + ".fits"), size)
    open(os.path.join(d, "downloaded"), "w").close()


def main(argv):
    inv = {o["id"]: o for o in load("inventory.json")["obs"]}
    keep = None
    if argv[:1] == ["--keep"]:
        keep, argv = int(argv[1]), argv[2:]
    ids = argv or load("subset.json")["order_by_time"]
    for oid in ids:
        d = obs_dir(oid)
        if os.path.exists(os.path.join(d, "extracted")) or os.path.exists(os.path.join(d, "downloaded")):
            continue
        while keep is not None:
            pend = [k for k in ids if os.path.exists(os.path.join(WORK, "stk", k, "downloaded"))
                    and not os.path.exists(os.path.join(WORK, "stk", k, "extracted"))]
            if len(pend) < keep:
                break
            time.sleep(30)
        log("downloading", oid)
        download_obs(inv[oid])
    log("all downloads done")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
