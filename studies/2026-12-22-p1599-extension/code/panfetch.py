from pan import *


def get(r):
    x, y = r["sky"]
    key = "ps/" + Path(r["file"]).name
    try:
        f = fetch(
            key,
            "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
            params=dict(
                ra=f"{x%360:.7f}",
                dec=f"{y:.7f}",
                size=240,
                format="fits",
                red=r["file"],
            ),
            timeout=65,
            attempts=3,
        )
        h = fits.getheader(f)
        tm = (
            Time(h["MJD-OBS"], format="mjd", scale=h["TIMESYS"].lower()).utc.mjd
            + h["EXPTIME"] / 172800.0
        )
        return dict(r, local=key, tm=tm, obs=h.get("EXP_NAME"))
    except Exception as e:
        return dict(r, error=str(e)[:130])


if __name__ == "__main__":
    js = load(R / "pan.json")["jobs"]
    out = []
    for r in Pool(4).map(get, js):
        out.append(r)
        if len(out) % 10 == 0:
            print(len(out), sum("error" in v for v in out), flush=True)
        save("pan_files", out)
