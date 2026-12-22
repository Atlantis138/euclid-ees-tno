from associate import *


def reveal(k, indices):
    survey = load(O / ("search" + k + ".json"))
    info = survey["info"]
    d = np.array(survey["offsets"])
    paths = []
    for i in indices:
        r = survey["trials"]["0"]["leads"][i]
        paths.append(d * r["rate"] + r["xy"])
    ds, w = collect(k, paths, info)
    for i, path, data in zip(indices, paths, ds):
        psf, imgs = measure(data, path, info, w)
        tag = k + "_" + str(i)
        draw(O / (tag + ".png"), imgs, tag + "   /   HSC R2, 2019 October 2")


if __name__ == "__main__":
    reveal(cmd[0], list(map(int, cmd[1:])))
