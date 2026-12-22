"""Archive access and reference metadata probes. No science images."""

from common import *

urls = [
    ("hscla", "https://hscla.mtk.nao.ac.jp/"),
    ("pdr", "https://hsc-release.mtk.nao.ac.jp/doc/"),
    ("smo", "https://smoka.nao.ac.jp/status/obslog/HSC/2020-10.txt"),
    ("jvo", "https://jvo.nao.ac.jp/portal/"),
    ("cadc", "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/capabilities"),
    (
        "canfar",
        "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="SELECT TOP 1 observationID FROM caom2.Observation",
        ),
    ),
    ("cfht", "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/cfht/"),
    ("ssois", "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/"),
    ("megapipe", "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/megapipe/"),
    (
        "ps1",
        "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
        dict(ra="10.14256", dec="6.41728", filters="grizy", type="warp"),
    ),
    (
        "mast",
        "https://mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv",
        dict(ra="10.14256", dec="6.41728", radius=".003"),
    ),
    ("skyview", "https://skyview.gsfc.nasa.gov/current/cgi/titlepage.pl"),
    (
        "eso",
        "https://archive.eso.org/tap_obs/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 1 obs_id FROM ivoa.ObsCore",
        ),
    ),
    (
        "gemini",
        "https://archive.gemini.edu/jsonsummary/ra=10.13-10.16/dec=6.40-6.43/Imaging/NotFail/OBJECT/",
    ),
    (
        "gaia",
        "https://gea.esac.esa.int/tap-server/tap/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 1 ra FROM gaiadr3.gaia_source",
        ),
    ),
    (
        "vizier",
        "https://vizier.cds.unistra.fr/viz-bin/asu-tsv",
        {
            "-source": "I/355/gaiadr3",
            "-c": "10.14256 +6.41728",
            "-c.rm": "3",
            "-out": "Source,RA_ICRS,DE_ICRS,pmRA,pmDE,Gmag",
        },
    ),
    (
        "boch",
        "https://datalab.noirlab.edu/query/query",
        dict(
            sql="select ra,dec from gaia_dr3.gaia_source limit 1",
            ofmt="csv",
            async_="False",
        ),
    ),
    ("ssobs", "https://astroarchive.noirlab.edu/api/adv_search/find/?limit=1"),
    ("smoka_main", "https://smoka.nao.ac.jp/"),
]


def inspect(item):
    key, url, *other = item
    try:
        f = query(
            "probe/" + key,
            url,
            params=other[0] if other else None,
            attempts=3,
            timeout=30,
        )
        result = dict(key=key, n=f.stat().st_size)
    except Exception as e:
        result = dict(key=key, error=str(e)[:100])
    print(key, str(result)[:155], flush=True)
    return result


if __name__ == "__main__":
    out = list(Pool(6).map(inspect, urls))
    save("services", out)
