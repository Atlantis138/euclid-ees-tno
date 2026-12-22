from shared import *
import re


def listing(s):
    ss = not s.startswith("la")
    auth = "HSCSSP" if ss else "HSCLA"
    root = (
        "https://hsc-release.mtk.nao.ac.jp/archive/filetree/"
        if ss
        else "https://hscla.mtk.nao.ac.jp/archive/files/"
    )
    try:
        f = fetch(
            "list/" + s.replace("/", "_"), root + s, auth=auth, attempts=2, timeout=60
        )
        names = re.findall('href="(.*?)"', f.read_text())
        print(
            s, len(names), names[:18], names[-3:] if len(names) > 18 else "", flush=True
        )
        return names
    except Exception as e:
        print(str(e)[:100])


if __name__ == "__main__":
    list(Pool(3).map(listing, cmd))
