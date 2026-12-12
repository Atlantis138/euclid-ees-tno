from pilot import *


def fetch(r):
    if r["md5sum"] + ".ls" not in [
        Path(k).name for k in json.load(open("results/MANIFEST.json"))["bytes_sha256"]
    ]:
        return
    ra, de = T(r["mjd"])[36]
    band = r["ifilter"][0]
    f = work / (r["md5sum"] + ".ls")
    if f.exists():
        return
    for j in range(2):
        try:
            a = requests.get(
                "https://www.legacysurvey.org/viewer/fits-cutout",
                params=dict(
                    ra=ra, dec=de, layer="ls-dr10", pixscale=0.4, size=1152, bands=band
                ),
                timeout=80,
            )
            a.raise_for_status()
            h = fits.open(io.BytesIO(a.content))
            if h[0].data is None:
                return
            f.write_bytes(a.content)
            print(r["md5sum"], len(a.content), flush=True)
            return
        except Exception as ex:
            print(str(ex)[:60], flush=True)
            time.sleep(10)


if __name__ == "__main__":
    list(
        ThreadPoolExecutor(1).map(
            fetch, [r for r in jobs.values() if r["OBJECT"] != "P5_color"]
        )
    )
