"""Phase 1, P5 helper: contact sheets for the by-eye part of the vetting (rules 2 spikes/ghosts and 4).

Packs the per-track stamp figures work/look/p1_<name>.png (from 19_reveal.py) of every track whose verdict in
data/phase1_vet.json is "awaiting eye check" (or of the names given) into sheets, in name order, every figure
scaled to the same height so all stamps have the same scale, each with a large label (name, tier, rate, mean
VIS, small zero-weight holes if any) so each track is looked at once. Viewing aid only: the decisions go into
data/phase1_vet_eye.json.

usage: python3 euclid-ees/pipeline/19b_sheets.py [--all-unidentified] [NAME ...]
Output: work/look/sheet_NN.png and work/look/sheets.json (which names are on which sheet)
"""
import json
import os
import sys

import matplotlib
from PIL import Image, ImageDraw, ImageFont

from common import WORK, load

LOOK = os.path.join(WORK, "look")
SHEET_W, SHEET_H, H, LAB, GAP = 1600, 1600, 190, 22, 8
FONT = ImageFont.truetype(os.path.join(os.path.dirname(matplotlib.__file__), "mpl-data/fonts/ttf/DejaVuSans.ttf"), 17)


def main(argv):
    V = {r["name"]: r for r in load("phase1_vet.json")["tracks"]}
    names = [a for a in argv if not a.startswith("--")]
    if not names:
        want = ("awaiting eye check", "kept", "rejected") if "--all-unidentified" in argv else ("awaiting eye check",)
        names = [n for n, r in V.items() if r["verdict"] in want]
    names = sorted(names)
    for f in os.listdir(LOOK):
        if f.startswith("sheet_"):
            os.remove(os.path.join(LOOK, f))
    tiles = []
    for n in names:
        im = Image.open(os.path.join(LOOK, f"p1_{n}.png")).convert("RGB")
        im = im.resize((int(im.width * H / im.height), H), Image.LANCZOS)
        if im.width > SHEET_W:
            im = im.resize((SHEET_W, int(H * SHEET_W / im.width)), Image.LANCZOS)
        r = V[n]
        mags = r["mags"]
        lab = f"{n}  T{r['tier']}  {r['rate']:.3f}\"/h  VIS {sum(mags) / len(mags):.2f}"
        if r.get("small_holes"):
            lab += "  [hole]"
        tiles.append((n, im, lab))
    sheets, cur, row, x, y = [], [], [], 0, 0
    for n, im, lab in tiles:
        if x + im.width > SHEET_W:
            cur.append(row)
            row, x = [], 0
            y += H + LAB + GAP
            if y + H + LAB > SHEET_H:
                sheets.append(cur)
                cur, y = [], 0
        row.append((n, im, lab, x))
        x += im.width + GAP
    if row:
        cur.append(row)
    if cur:
        sheets.append(cur)
    index = {}
    for k, rows in enumerate(sheets):
        sheet = Image.new("RGB", (SHEET_W, len(rows) * (H + LAB + GAP)), "white")
        dr = ImageDraw.Draw(sheet)
        for j, row in enumerate(rows):
            y = j * (H + LAB + GAP)
            for n, im, lab, x in row:
                dr.text((x + 2, y), lab, fill=(180, 40, 0), font=FONT)
                sheet.paste(im, (x, y + LAB))
        sheet.save(os.path.join(LOOK, f"sheet_{k:02d}.png"))
        index[f"sheet_{k:02d}"] = [n for row in rows for n, *_ in row]
    with open(os.path.join(LOOK, "sheets.json"), "w") as f:
        json.dump(index, f, indent=1)
    print(len(names), "tracks on", len(index), "sheets")


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
