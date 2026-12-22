"""Serial backoff for missed templates and small-batch recomputation."""

from skydata import *

if __name__ == "__main__":
    label = cmd[0]
    rows = load(R / ("refs_" + label + ".json"))
    for j, r in enumerate(rows):
        if "ref" in r:
            continue
        time.sleep(4)
        q = template({k: v for k, v in r.items() if k != "referror"})
        print(j, q.get("referror", "ok"), flush=True)
        rows[j] = q
    save("refs_" + label, rows)
