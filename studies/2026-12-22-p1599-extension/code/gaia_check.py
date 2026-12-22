"""Check row limits and identify stellar calibrators without target photometry."""

from shared import *

ranges = [(0, 3), (3, 6), (6, 10.000001), (356, 360)]


def catalog(num):
    if num == "hsc":
        cond = "ra BETWEEN 7.8 AND 8.8 AND dec BETWEEN 3.3 AND 4.1"
        extra = "AND astrometric_params_solved IN (31,95) AND phot_g_mean_mag BETWEEN 16 AND 20.8"
    else:
        a, b = ranges[num]
        cond = f"ra >= {a} AND ra < {b} AND dec BETWEEN -2 AND 5"
        extra = "AND phot_g_mean_mag BETWEEN 16 AND 20 AND bp_rp BETWEEN 0.5 AND 1.6"
    q = f"SELECT ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE {cond} AND ruwe<1.4 AND pmra IS NOT NULL {extra}"
    path = fetch(
        f"gaia/check{num}.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        timeout=120,
        attempts=4,
    )
    a = np.genfromtxt(path, skip_header=1, delimiter=",")
    print(num, len(a), flush=True)
    assert 0 < len(a) < 50000
    return a


if __name__ == "__main__":
    catalog("hsc")
    for i in range(len(ranges)):
        catalog(i)
