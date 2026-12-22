from shared import *

queries = {
    "cadc": (
        "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 1 observationID FROM caom2.Observation",
        ),
    ),
    "cadc2": ("https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/ssois/",),
    "cadc3": ("https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/capabilities",),
    "smoka": ("https://smoka.nao.ac.jp/",),
    "hsc": ("https://hsc-release.mtk.nao.ac.jp/doc/",),
    "hsc4": ("https://hsc-release.mtk.nao.ac.jp/doc/index.php/data-access__pdr4/",),
    "la": ("https://hscla.mtk.nao.ac.jp/",),
    "log": ("https://smoka.nao.ac.jp/status/obslog/HSC/2021-10.txt",),
    "jvo": ("https://jvo.nao.ac.jp/portal/",),
    "eso": (
        "https://archive.eso.org/tap_obs/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 1 obs_id FROM ivoa.ObsCore",
        ),
    ),
    "cfht": ("https://www.cfht.hawaii.edu/en/science/",),
    "oss": (
        "https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/community/oss oss/".replace(
            "oss oss", "ossos"
        ),
    ),
    "cfhtcadc": ("https://www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/en/cfht/",),
    "cfht2": ("https://www.cadc.hia.nrc.gc.ca/en/cfht/",),
    "hscdir": ("https://hsc-release.mtk.nao.ac.jp/archive/filetree/", None, "HSCSSP"),
    "ladir": ("https://hscla.mtk.nao.ac.jp/archive/files/", None, "HSCLA"),
}


def check(k):
    u, *kw = queries[k]
    try:
        f = fetch(
            "access/" + k,
            u,
            params=kw[0] if kw else None,
            auth=kw[1] if len(kw) > 1 else None,
            attempts=3,
            timeout=25,
        )
        print(k, f.stat().st_size, f.read_text(errors="ignore")[:50], flush=True)
    except Exception as e:
        print(k, str(e)[:80], flush=True)


if __name__ == "__main__":
    list(Pool(5).map(check, queries))
