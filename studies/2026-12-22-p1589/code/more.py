from subextra import *

q = load(O / "profile.json")
t = Time(["2019-10-02T09:00:00"])
path = track(t)
a = path(q[43]["p"])[0]
vec = path(q[44]["p"])[0] - a
vec /= np.linalg.norm(vec)
tasks = [("control", 10.1425, 6.4173, 32, "R", False)]
for j in [-1, 1]:
    ra, de = a + j * 110 * vec / 3600
    tasks.append(("wing" + str(j), ra, de, 60, "R", False))
print(tasks, flush=True)
out = []
for row in Pool(2).map(warp, tasks):
    out.append(row)
    dump(O / "wings.json", out)
