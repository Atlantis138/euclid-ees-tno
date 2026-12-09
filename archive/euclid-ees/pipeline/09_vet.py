"""S9 vetting: three-epoch cutout strips for every motion candidate.

For each track in data/motion.json: a 6" stamp from every stack it is
detected in (cut from S3 with a range request), centred on the track's
position at that stack's epoch, plus a "static" column centred on the FIRST
detection's sky position in every stack (a real mover leaves that spot; a
static artefact stays). Also a difference against the median of the other
stacks at the moving position.

Output: work/look/cand_<n>.png, data/vet.json (simple numerical vetting:
peak S/N of the mover in each stack, and of the static position).
"""
import os
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.io import fits  # noqa: E402
from astropy.wcs import WCS, FITSFixedWarning  # noqa: E402

from common import WORK, load, log, save, stack_cutout  # noqa: E402

warnings.simplefilter("ignore", FITSFixedWarning)
HALF = 30           # px -> 6" stamps


def cat(oid):
    return np.load(os.path.join(WORK, "cat", oid + ".npz"))


def main():
    m = load("motion.json")
    tracks = m["tier1"] + m["tier2"]
    out = []
    for n, t in enumerate(tracks):
        dets = t["dets"]
        pos = []
        for d in dets:
            c = cat(d["obs"])
            pos.append((d["obs"], float(c["ra_c"][d["i"]]), float(c["dec_c"][d["i"]]), float(c["mag"][d["i"]])))
        ra0, de0 = pos[0][1], pos[0][2]
        fig, ax = plt.subplots(2, len(dets), figsize=(2.6 * len(dets), 5.4), squeeze=False)
        rec = dict(n=n, tier=t["tier"], rate=t["rate"], pa=t["pa"], mags=t["mags"], ident=t.get("ident"),
                   ra0=ra0, dec0=de0, stacks=[])
        for k, (oid, ra, de, mag) in enumerate(pos):
            for row, (r_, d_) in enumerate([(ra, de), (ra0, de0)]):
                cut = stack_cutout(oid, r_, d_, HALF)
                if cut is None:
                    continue
                img, x0, y0, wh, xf, yf = cut
                bg = np.median(img)
                rms = 1.4826 * np.median(np.abs(img - bg))
                a = ax[row, k]
                a.imshow(img - bg, origin="lower", cmap="gray_r", vmin=-2 * rms, vmax=8 * rms)
                cx, cy = xf - x0, yf - y0
                a.plot([cx - 9, cx - 4], [cy, cy], color="#e76624", lw=1.5)
                a.plot([cx, cx], [cy + 4, cy + 9], color="#e76624", lw=1.5)
                a.set_xticks([])
                a.set_yticks([])
                if row == 0:
                    a.set_title(f"{oid}  t={dets[k]['t_h']:.1f} h\nVIS {mag:.2f}", fontsize=8)
                else:
                    a.set_title("first-epoch position", fontsize=7)
                # peak S/N inside 3 px of the centre
                yy, xx = np.mgrid[:img.shape[0], :img.shape[1]]
                r = np.hypot(xx - cx, yy - cy)
                sn = float((img[r <= 2.5] - bg).sum() / (rms * np.sqrt((r <= 2.5).sum())))
                if row == 0:
                    rec["stacks"].append(dict(obs=oid, mover_sn=round(sn, 1)))
                else:
                    rec["stacks"][-1]["static_sn"] = round(sn, 1)
        title = f"#{n} tier {t['tier']}  rate {t['rate']:.3f}\"/h  PA {t['pa']:.0f}"
        if t.get("ident"):
            title += f"  = {t['ident']['name']}"
        fig.suptitle(title, fontsize=9)
        fig.savefig(os.path.join(WORK, "look", f"cand_{n}.png"), dpi=110, bbox_inches="tight")
        plt.close(fig)
        out.append(rec)
        log(rec)
    save("vet.json", dict(note="mover_sn: aperture S/N (r=2.5 px, pixel-rms based, indicative only) at the track "
                               "position; static_sn: at the first-epoch sky position in that stack", tracks=out))


if __name__ == "__main__":
    sys.exit(main())
