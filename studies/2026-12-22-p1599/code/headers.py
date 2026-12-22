from noir import *


def run(r):
    key = r["md5sum"]
    try:
        fetch(
            "decam/" + key + ".json",
            HOST + "/api/header/" + key + "/",
            params={"format": "json"},
        )
    except Exception as ex:
        print(key, str(ex)[:80], flush=True)


if __name__ == "__main__":
    data = select("validation")
    print(len(data), flush=True)
    with Pool(3) as pool:
        list(pool.map(run, data))
