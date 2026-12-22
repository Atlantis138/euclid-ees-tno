"""Public Subaru observation-log availability probes. Metadata only."""

from base import *

home = "https://smoka.nao.ac.jp"


def getlog(arg):
    url = home + arg
    name = "smoka/" + (arg.strip("/").replace("/", "_") or "home")
    try:
        f = fetch(name, url, attempts=3, timeout=35)
        print(name, f.stat().st_size, flush=True)
        return dict(url=url, file=name, bytes=f.stat().st_size)
    except Exception as e:
        print(name, str(e)[:65], flush=True)
        return dict(url=url, error=str(e)[:120])


if __name__ == "__main__":
    rows = list(
        Pool(2).map(
            getlog,
            [
                "/",
                "/status/obslog/HSC/",
                "/status/obslog/HSC/2021-10.txt",
                "/status/obslog/HSC/2020-10.txt",
            ],
        )
    )
    dump(O / "smoka.json", rows)
