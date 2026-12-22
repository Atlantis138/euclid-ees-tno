"""Allow the image server to cool down before retrying only missing fields, serially."""

from templates import *

if __name__ == "__main__":
    q = load(R / "templates_target.json")
    rows = sample_rows(False)
    geo = load(R / "width.json")["geometry"]
    assert len(rows) == len(q)
    if any("key" not in r for r in q):
        time.sleep(60)
    for i, r in enumerate(q):
        if "key" in r:
            continue
        response = reference((i, rows[i], geo[i], False))
        print(i, response.get("key", response), flush=True)
        q[i] = response
        save("templates_target", q)
        time.sleep(3)
