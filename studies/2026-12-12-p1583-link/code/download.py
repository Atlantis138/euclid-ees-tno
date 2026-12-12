from eph import *
from chip import *
import time

work = Path("/tmp/p5")
(work / "headers").mkdir(parents=True, exist_ok=True)
T = load()


def task(r):
    key = r["md5sum"]
    f = work / (key + ".fits")
    if f.exists():
        return
    for j in range(3):
        try:
            h = header(key, work)
            ra, de = T(r["mjd"])[36]
            if r["OBJECT"] == "P5_color":
                ra, de = 12.832269, 5.751504
            chips = find_ccd(
                h,
                dict(
                    ra_deg=ra,
                    dec_deg=de,
                    operational_major_arcsec=0,
                    alternate_radec_deg={"a": [ra, de]},
                ),
                200,
            )
            if not chips:
                print("gap", key, flush=True)
                return
            r1 = requests.get(
                f"{HOST}/api/retrieve/{key}/",
                params={"hdus": "0," + ",".join(str(c["hdu"]) for c in chips)},
                timeout=120,
            )
            r1.raise_for_status()
            with fits.open(io.BytesIO(r1.content)) as hh:
                assert len(hh) > 1
            f.write_bytes(r1.content)
            print(key, len(r1.content), flush=True)
            return
        except Exception as ex:
            print(key, str(ex)[:80], flush=True)
            time.sleep(2**j)


if __name__ == "__main__":
    a = {
        r["dateobs_center"]: r
        for r in json.load(open("results/noir.json"))
        if r["center"] < 1.12
        and (
            ("2023-08" <= r["caldat"] < "2023-12-21")
            or (r["OBJECT"] == "P5_color" and r["ifilter"][0] in "ri")
        )
    }
    json.dump(a, open("results/jobs.json", "w"))
    list(
        ThreadPoolExecutor(6).map(
            task, sorted(a.values(), key=lambda r: r["OBJECT"] != "P5_color")
        )
    )
