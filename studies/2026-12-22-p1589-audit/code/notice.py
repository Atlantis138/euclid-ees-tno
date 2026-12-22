"""Capture the error body as well as the status, for the official archive notice."""

from common import *
import re


def check(q):
    name, url = q
    try:
        utc = datetime.datetime.now(datetime.timezone.utc).isoformat()
        r = requests.get(url, timeout=22)
        name = "notice/" + name
        f = D / name
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(r.content)
        print(
            name,
            r.status_code,
            len(r.content),
            re.sub(
                r"\s+", " ", re.sub("<[^>]+>", " ", r.content.decode("utf8", "ignore"))
            )[:700],
            flush=True,
        )
        return dict(
            file=name,
            url=url,
            status=r.status_code,
            bytes=len(r.content),
            utc=utc,
            sha256=hashlib.sha256(r.content).hexdigest(),
        )
    except Exception as e:
        return dict(url=url, error=str(e)[:90], utc=utc)


if __name__ == "__main__":
    save(
        "notice",
        list(
            Pool(3).map(
                check,
                [
                    ("smoka", "https://smoka.nao.ac.jp/"),
                    ("naoj", "https://www.adc.nao.ac.jp/"),
                    ("subaru", "https://subarutelescope.org/Observing/SMOKA/"),
                ],
            )
        ),
    )
