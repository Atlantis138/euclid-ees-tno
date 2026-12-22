"""Make small sampled maps as products arrive, then run the frozen search on the full list."""

from extension import *
import time

if __name__ == "__main__":
    tag = cmd[0]
    expected = len(select(tag))
    done = 0
    while done < expected:
        try:
            rows = load(O / ("jobs_" + tag + ".json"))
        except (FileNotFoundError, json.JSONDecodeError):
            time.sleep(3)
            continue
        for r in rows[done:]:
            if r.get("files"):
                frame(r)
            done += 1
            print(done, expected, flush=True)
        if done < expected:
            time.sleep(3)
    scan(tag)
