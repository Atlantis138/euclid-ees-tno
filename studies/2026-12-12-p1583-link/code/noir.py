import requests, json, time, concurrent.futures as cf
from pathlib import Path


def get(year):
    f = Path("/tmp/noir" + str(year))
    if f.exists():
        return
    q = dict(
        outfields="archive_filename md5sum ra_center dec_center dateobs_center exposure ifilter proposal proc_type prod_type OBJECT caldat release_date seeing".split(),
        search=[
            ["caldat", f"{year}-01-01", f"{year}-12-31"],
            ["instrument", "decam"],
            ["ra_center", 0, 24],
            ["dec_center", -9, 14],
            ["prod_type", "image"],
            ["proc_type", "instcal"],
            ["obs_type", "object"],
        ],
    )
    for j in range(3):
        try:
            r = requests.post(
                "https://astroarchive.noirlab.edu/api/adv_search/find/",
                params={"limit": 0},
                json=q,
                timeout=80,
            )
            print(year, r.status_code, len(r.content), flush=True)
            if isinstance(r.json(), list):
                f.write_bytes(r.content)
                return
        except Exception as ex:
            print(ex)
        time.sleep(3**j)


if __name__ == "__main__":
    list(
        cf.ThreadPoolExecutor(4).map(
            get,
            [
                2023,
                2024,
                2022,
                2025,
                2021,
                2020,
                2019,
                2018,
                2017,
                2016,
                2015,
                2014,
                2013,
                2012,
                2026,
            ],
        )
    )
