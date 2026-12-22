"""Reuse the original frozen data and orbit model without writing its outputs."""

from pathlib import Path
import sys, argparse

here = Path(__file__).resolve().parents[1]
prior = here.parent / "2026-12-22-p1589"
old = prior / "results"
sys.path.insert(1, str(prior / "code"))
p = argparse.ArgumentParser(add_help=False)
p.add_argument("--out", type=Path, default=here / "results")
pa, extra = p.parse_known_args()
sys.argv = [sys.argv[0], *extra]
from base import *

R = pa.out
R.mkdir(exist_ok=True, parents=True)
D = W / "audit"
D.mkdir(exist_ok=True, parents=True)
par = load(here / "config/audit.json")


def read(name):
    return load(old / (name + ".json"))


def save(name, q):
    dump(R / (name + ".json"), q)


def query(key, url, **kw):
    return fetch("audit/requests/" + key, url, **kw)
