"""Byte-range access to the public IRSA Euclid DR1 VIS_QUAD files (read only)."""
import random
import threading
import time

import requests

BASE = "https://nasa-irsa-euclid-dr1.s3.amazonaws.com/dr1/VIS_QUAD"
NX, NY = 2048, 2066
HS = 8640                                             # one extension header, bytes
STRIDE = HS + ((NX * NY * 4 + 2879) // 2880) * 2880
EXPECTED = 17280 + 432 * STRIDE                       # full DET file length
_tl = threading.local()


def offset(q, k):
    """Byte offset of the header of plane k (0 SCI, 1 RMS, 2 FLG) of quadrant q (1-based)."""
    return 17280 + (3 * (q - 1) + k) * STRIDE


def url_of(visit, fn):
    return f"{BASE}/{visit}/{fn}"


def session():
    s = getattr(_tl, "s", None)
    if s is None:
        s = _tl.s = requests.Session()
    return s


def readpart(url, start, count, tries=6):
    """Exact range read. Any answer other than the exact 206 range is an error."""
    end = start + count - 1
    err = None
    for j in range(tries):
        try:
            r = session().get(url, headers={"Range": f"bytes={start}-{end}", "Accept-Encoding": "identity"}, timeout=60)
            if r.status_code in (500, 502, 503, 504, 429):
                raise IOError(f"HTTP {r.status_code}")
            if r.status_code != 206 or r.headers.get("Content-Range", "") != f"bytes {start}-{end}/{EXPECTED}":
                raise ValueError(f"unexpected answer {r.status_code} {r.headers.get('Content-Range')}")
            if len(r.content) != count:
                raise IOError("short read")
            return r.content, r.headers.get("ETag", "")
        except ValueError:
            raise
        except Exception as e:                        # noqa: BLE001  transient network errors
            err = e
            _tl.s = None
            time.sleep(min(30, 1.5 ** j + random.random()))
    raise IOError(f"failed after {tries} tries: {err!r}")
