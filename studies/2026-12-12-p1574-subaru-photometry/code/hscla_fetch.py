"""Download the HSCLA la2020 CORR CCD frames listed in results/hscla_index.json (target CCD per visit).

Proxy-injected authentication; resumable (skips complete files; checks Content-Length).

usage: python3 hscla_fetch.py --index results/hscla_index.json --work $WORK/hscla [--threads 4]
"""
import argparse, json, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests


def one(url, path):
    for k in range(6):
        try:
            with requests.get(url, stream=True, timeout=(30, 300)) as r:
                r.raise_for_status()
                n = int(r.headers.get("Content-Length", 0))
                if path.exists() and n and path.stat().st_size == n:
                    return path.name, n, "cached"
                tmp = path.with_suffix(".part")
                with open(tmp, "wb") as f:
                    for b in r.iter_content(1 << 20):
                        f.write(b)
                if n and tmp.stat().st_size != n:
                    raise IOError("short read")
                tmp.replace(path)
                return path.name, n, "ok"
        except (requests.RequestException, IOError) as e:
            err = repr(e)
            time.sleep(5 + 10 * k)
    return path.name, 0, "failed " + err


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--index", type=Path, required=True)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    d = json.loads(a.index.read_text())
    jobs = []
    for r in d["visits"]:
        for h in r["hits"]:
            name = f"CORR-{r['visit']:07d}-{h['ccd']}.fits"
            jobs.append((f"{d['base']}/{r['dir']}/HSC-R2/corr/{name}", a.work / name))
    a.work.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(a.threads) as ex:
        for res in ex.map(lambda j: one(*j), jobs):
            print(*res, flush=True)


if __name__ == "__main__":
    main()
