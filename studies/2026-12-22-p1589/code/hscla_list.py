from base import *
import re

base = index()["base"]
if __name__ == "__main__":
    f = fetch("list.html", base + "/", auth="HSCLA")
    print(f.stat().st_size, f.read_text()[:300])
    for l in f.read_text().splitlines():
        if "0283" in l or "2019-10-02" in l:
            print(l[:200])


def listing(d):
    try:
        f = fetch(
            "list" + d + ".html",
            base + "/" + d + "/HSC-R2/corr/",
            auth="HSCLA",
            timeout=120,
        )
        m = re.findall("CORR-(.+?)-(\\d{3})\\.fits", f.read_text())
        visits = sorted(set(v for v, c in m))
        print(d, len(visits), visits[:2], visits[-2:], flush=True)
        return {v: sorted(set(c for vv, c in m if v == vv)) for v in visits}
    except Exception as e:
        print(str(e)[:100])


if __name__ == "__main__":
    for d in ["02831", "02830"]:
        m = listing(d)
        if m and "0185192" in m:
            break
