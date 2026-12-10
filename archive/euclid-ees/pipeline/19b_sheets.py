"""Phase 1, P5 helper: contact sheets for the by-eye part of the vetting (rules 2 spikes/ghosts and 4).

Tiles the per-track stamp figures work/look/p1_<name>.png (from 19_reveal.py) of every track whose verdict in
data/phase1_vet.json is "awaiting eye check" (or of the names given) into sheets of ROWS x COLS tracks, in
name order, so each one is looked at once. Viewing aid only: the decisions go into data/phase1_vet_eye.json.

usage: python3 euclid-ees/pipeline/19b_sheets.py [--all-unidentified] [NAME ...]
Output: work/look/sheet_NN.png and work/look/sheets.json (which names are on which sheet)
"""
import json
import os
import sys

from PIL import Image

from common import WORK, load

LOOK = os.path.join(WORK, "look")
ROWS, COLS, W = 5, 2, 780


def main(argv):
    names = [a for a in argv if not a.startswith("--")]
    if not names:
        V = load("phase1_vet.json")["tracks"]
        want = ("awaiting eye check", "kept", "rejected") if "--all-unidentified" in argv else ("awaiting eye check",)
        names = [r["name"] for r in V if r["verdict"] in want]
    names = sorted(names)
    for f in os.listdir(LOOK):
        if f.startswith("sheet_"):
            os.remove(os.path.join(LOOK, f))
    index = {}
    per = ROWS * COLS
    for s in range(0, len(names), per):
        chunk = names[s:s + per]
        ims = []
        for n in chunk:
            im = Image.open(os.path.join(LOOK, f"p1_{n}.png")).convert("RGB")
            ims.append(im.resize((W, int(im.height * W / im.width)), Image.LANCZOS))
        rowh = [max(im.height for im in ims[r * COLS:(r + 1) * COLS]) for r in range((len(ims) + COLS - 1) // COLS)]
        sheet = Image.new("RGB", (COLS * W + (COLS - 1) * 12, sum(rowh) + 10 * (len(rowh) - 1)), "white")
        y = 0
        for r, h in enumerate(rowh):
            for c, im in enumerate(ims[r * COLS:(r + 1) * COLS]):
                sheet.paste(im, (c * (W + 12), y))
            y += h + 10
        k = s // per
        sheet.save(os.path.join(LOOK, f"sheet_{k:02d}.png"))
        index[f"sheet_{k:02d}"] = chunk
    with open(os.path.join(LOOK, "sheets.json"), "w") as f:
        json.dump(index, f, indent=1)
    print(len(names), "tracks on", len(index), "sheets")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
