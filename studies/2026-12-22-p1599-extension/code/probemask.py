from shared import *

if __name__ == "__main__":
    info = []
    for r in load(R / "hsc_inventory.json"):
        if r["match"] and int(r["mjd"]) in [59139, 58455]:
            with tarfile.open(W / ("warp/" + r["source"] + ".tar")) as tar:
                m = next(m for m in tar if m.name.endswith(str(r["visit"]) + ".fits"))
                with fits.open(io.BytesIO(tar.extractfile(m).read())) as h:
                    a = h[1].data
                    v = (
                        np.isfinite(a)
                        & (h[2].data & 6047 == 0)
                        & np.isfinite(h[3].data)
                        & (h[3].data > 0)
                    )
                    coord = coords(r["mjd"])[0, 0]
                    xy = WCS(h[1].header).all_world2pix(coord[None], 0)[0]
                    info.append(
                        dict(r, pred=coord, xy=xy, valid=int(v.sum()), pixels=v.size)
                    )
                    print(r["visit"], xy, v.sum())
    save("tiny", info)
