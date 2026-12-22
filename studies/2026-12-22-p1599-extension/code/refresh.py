"""Apply the same estimator after template retry and completion of Gaia coverage."""

from decsky import *

if __name__ == "__main__":
    k = "prior"
    rows = load(R / "dec_prior.json")
    refs = load(R / "refs_prior.json")
    out = []
    for q, r in zip(rows, refs):
        assert q["id"] == r["id"]
        if ("diff" not in q and "ref" in r) or r["source"] == "late":
            q = measure(r)
            print(r["expnum"], q["cal"]["n"], flush=True)
        out.append(q)
    save("dec_prior", clean(out))
