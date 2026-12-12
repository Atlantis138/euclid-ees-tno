from shift import *

for r in json.load(open("results/cadc.json")):
    if r["productID"] not in ["2513919p", "2513920p", "2513921p"]:
        continue
    t = float(r["time_bounds_lower"]) + 30 / 86400
    x, y = T(t)[36]
    f = Path("/tmp/" + r["productID"] + ".fits")
    for j in range(3):
        if f.exists():
            break
        try:
            a = requests.get(
                "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync",
                params=dict(
                    ID="cadc:CFHT/" + r["productID"] + ".fits.fz",
                    CIRCLE=f"{x} {y} 0.05",
                ),
                timeout=80,
            )
            print(a.status_code, len(a.content), flush=True)
            a.raise_for_status()
            f.write_bytes(a.content)
        except Exception as ex:
            print(str(ex)[:100])
            time.sleep(3**j)
    if not f.exists():
        continue
    for h in fits.open(f):
        if h.data is None or h.data.ndim != 2:
            continue
        u, v = WCS(h.header).all_world2pix(x, y, 0)
        print(r["productID"], x, y, u, v, h.data.shape)
        if min(u, v, h.data.shape[0] - v, h.data.shape[1] - u) < 15:
            continue
        b = h.data.astype(float)
        b = np.nan_to_num(b - np.nanmedian(b))
        z = gaussian_filter(b, 2) - gaussian_filter(b, 18)
        print(
            f,
            x,
            y,
            (map_coordinates(z, [[v], [u]], order=1)[0] - np.median(z)) / mad(z),
            flush=True,
        )
