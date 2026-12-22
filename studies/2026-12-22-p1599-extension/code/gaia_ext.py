from shared import *

if __name__ == "__main__":
    q = "SELECT ra,dec,pmra,pmdec,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE ra BETWEEN 16 AND 19 AND dec BETWEEN 6 AND 8.5 AND ruwe<1.4 AND phot_g_mean_mag BETWEEN 16 AND 20 AND pmra IS NOT NULL AND bp_rp BETWEEN 0.5 AND 1.6"
    f = fetch(
        "gaia/june.csv",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        params=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q),
        timeout=90,
        attempts=3,
    )
    print(f.stat().st_size)
