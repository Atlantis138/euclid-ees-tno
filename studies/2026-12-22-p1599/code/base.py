from pathlib import Path
import json, numpy as np, time, sys, os, requests, hashlib, datetime, argparse, subprocess
from concurrent.futures import ThreadPoolExecutor as Pool

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser()
parser.add_argument(
    "--work",
    type=Path,
    default=Path(os.getenv("WORK", "/tmp/euclid-ees-tno-work/p1599")),
)
parser.add_argument("--out", type=Path, default=root / "results")
args, cmd = parser.parse_known_args()
W, O = args.work, args.out
A = root.parents[1] / "archive/euclid-ees"
P = root.parent / "2026-12-12-p1583-link"


def load(p):
    return json.loads(p.read_text())


def dump(p, obj):
    p.write_text(
        json.dumps(obj, default=lambda v: v.tolist(), allow_nan=False, indent=1) + "\n"
    )


cfg = load(root / "config/search.json")
for p in [W, O, W / "log"]:
    p.mkdir(parents=True, exist_ok=True)


def fetch(
    key, url, span=None, auth=None, params=None, attempts=4, timeout=90, post=None
):
    path = W / key
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return path
    headers = {} if not span else dict(Range=f"bytes={span[0]}-{sum(span)-1}")
    credentials = (
        tuple(os.environ[auth + "_" + x] for x in ["USERNAME", "PASSWORD"])
        if auth
        else None
    )
    rec = dict(
        product=key, url=url, params=params, headers=headers, post=post, errors=[]
    )
    log = W / "log" / hashlib.sha256(key.encode()).hexdigest()
    if log.exists():
        rec["errors"] = load(log)["errors"]
    shared = Path(os.getenv("P1589_CACHE", str(W.parent / "p1589")))
    source = shared / key
    prior = shared / "log" / log.name
    if source.is_file() and prior.exists():
        saved = load(prior)
        if all(
            saved.get(k) == rec[k] for k in ("url", "post", "params", "headers")
        ) and saved.get("sha256"):
            with source.open("rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            if digest == saved["sha256"]:
                path.symlink_to(source.resolve())
                dump(log, dict(saved, reused=True))
                return path
    for k in range(attempts):
        rec["utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
        try:
            r = requests.request(
                "POST" if post else "GET",
                url,
                json=post,
                params=params,
                headers=headers,
                auth=credentials,
                timeout=timeout,
            )
            r.raise_for_status()
            if span and (
                r.status_code != 206
                or not r.headers.get("Content-Range", "").startswith(
                    f"bytes {span[0]}-"
                )
                or len(r.content) != span[1]
            ):
                raise ValueError(f"range {r.status_code} {len(r.content)}")
            rec.update(
                size=len(r.content), sha256=hashlib.sha256(r.content).hexdigest()
            )
            path.write_bytes(r.content)
            dump(log, rec)
            return path
        except Exception as ex:
            rec["errors"].append([rec["utc"], str(ex)[:160]])
            dump(log, rec)
            if k == attempts - 1 or getattr(
                getattr(ex, "response", None), "status_code", 0
            ) in (401, 403, 404):
                raise
            time.sleep(2**k)


def index():
    f = W / "index.json"
    if not f.exists():
        f.write_bytes(subprocess.check_output(["git", "show", cfg["index"]], cwd=root))
    return load(f)


def visits(north=True):
    return [
        v
        for v in index()["visits"]
        if v["ra_bore"].startswith(("00:41", "00:42"))
        and v["dec_bore"].startswith("+06" if north else ("+05", "+04"))
    ]


def url(v, c):
    return f"{index()['base']}/{v['dir']}/HSC-R2/corr/CORR-{v['visit']:07d}-{int(c):03d}.fits"


if __name__ == "__main__":
    if "manifest" in cmd:
        dump(
            O / "MANIFEST.json",
            dict(
                index=cfg["index"],
                index_sha256=hashlib.sha256(
                    (W / "index.json").read_bytes()
                ).hexdigest(),
                requests=sorted(
                    [load(p) for p in (W / "log").iterdir()], key=lambda r: r["product"]
                ),
            ),
        )
    else:
        urls = [
            "https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp",
            "https://www.minorplanetcenter.net/iau/ITF/itf.txt.gz",
            "https://www.minorplanetcenter.net/iau/MPCORB/Distant.txt",
            "https://www.minorplanetcenter.net/iau/lists/ObsCodes.html",
        ]

        def task(u):
            try:
                print(fetch(Path(u).name, u), flush=True)
            except Exception as e:
                print(e)

        with Pool(4) as pool:
            fs = [pool.submit(task, u) for u in urls]
            index()
            for f in fs:
                f.result()
