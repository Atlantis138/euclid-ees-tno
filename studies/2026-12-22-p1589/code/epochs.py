"""Archive targeting aid for T09. No catalogue or external action."""

from predict import *

z = load(O / "fit_link.json")
profile = load(O / "profile.json")
bound = [q for q in profile if q["el"][0] > 0 and q["chi"] <= z["chi2"] + 4]
rows = []
for year in range(2003, 2027):
    for month in [8, 9, 10, 11, 12]:
        date = f"{year}-{month:02d}-16T11:00:00"
        t = Time([date])
        fn = track(t)
        q, S = ellipse(z, fn)
        vals, vec = np.linalg.eigh(S[0])
        major = vec[:, 1]
        if major[0] < 0:
            major = -major
        path = np.array([fn(r["p"])[0] for r in bound])
        offsets = residual(path, np.broadcast_to(q, path.shape))
        shift = offsets @ major
        rate = track(t + [-0.5, 0.5] * u.hour)(z["p"])
        rows.append(
            dict(
                utc=date,
                ra=q[0, 0],
                dec=q[0, 1],
                dE_h=residual(rate[1:], rate[:1])[0, 0],
                dN_h=residual(rate[1:], rate[:1])[0, 1],
                sigma_major_as=np.sqrt(vals[1]),
                sigma_minor_as=np.sqrt(vals[0]),
                pa_deg=np.degrees(np.arctan2(*major)),
                profile4_lo_as=shift.min(),
                profile4_hi_as=shift.max(),
            )
        )
dump(O / "epochs.json", rows)
with (O / "epochs.csv").open("w") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
