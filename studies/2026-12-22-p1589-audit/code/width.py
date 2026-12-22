"""Transverse covariance modes at fixed range rate, before image ranking."""

from cross import *
from stack import scale, WCS, fits


def inputs_decam():
    return [
        dict(r, group=(0 if r["caldat"] < "2023" else 1) if tag == "recent" else 2)
        for tag in ["recent", "validation"]
        for r in read("jobs_" + tag)
        if r.get("files")
    ]


def modes(rows):
    p = np.array(read("fit_link")["p"])
    # use the precision matrix at the actual optimum
    J = derivative(geometry()[0], p)
    L = np.linalg.cholesky(np.linalg.inv(J[:, :5].T @ J[:, :5]))
    coeff = []
    out = []
    tn = []
    for r in rows:
        fn = track(Time([r["mjd"]], format="mjd"), W84)
        center = fn(p)[0]
        co = scale(center)
        A = derivative(fn, p) * co[:, None]
        u = (
            (fn(read("profile")[44]["p"])[0] - fn(read("profile")[42]["p"])[0])
            * co
            / 0.16
        )
        v = np.array([-u[1], u[0]]) / np.linalg.norm(u)
        coeff.append(A[:, :5] @ L)
        tn.append(v)
        out.append(
            dict(id=r["md5sum"], group=r["group"], position=center, tangent=u, normal=v)
        )
    C = np.array(coeff)
    U = np.array(tn)
    T = (C * U[:, :, None]).sum(1)
    _, s, V = np.linalg.svd(T, full_matrices=False)
    for r, m in zip(out, C @ V.T):
        r.update(delta=m, sigma=np.linalg.norm(m, axis=1))
    return dict(geometry=out, s=s / np.sqrt(len(rows)), basis=L @ V.T)


if __name__ == "__main__":
    rows = inputs_decam()
    q = modes(rows)
    save("width", q)
    print(q["s"])
    for j in range(3):
        sel = [r for r in q["geometry"] if r["group"] == j]
        print(
            j,
            len(sel),
            np.percentile([np.linalg.norm(r["tangent"]) for r in sel], [0, 50, 100]),
            np.max([np.linalg.norm(r["delta"], axis=0) for r in sel], 0),
        )
