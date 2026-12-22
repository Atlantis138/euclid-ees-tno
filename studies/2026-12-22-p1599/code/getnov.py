from predict import *

if __name__ == "__main__":
    r = load(O / "prediction.json")["noP5"][0]
    f = warp(("NOV", *r["sky"], 136, "G", True))
    f["state"] = r["p"]
    dump(O / "NOV.json", f)
