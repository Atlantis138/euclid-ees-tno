# Research brief: P1-574

A short research brief for professional astronomers. It covers the Euclid EES slow-mover search and the candidate
TNO P1-574.

- `Peng_2026_Euclid-EES_slow-movers_P1-574.pdf`: the brief (4 pages).
- `Peng_2026_Euclid-EES_slow-movers_P1-574_zh.pdf`: Chinese translation of the brief, for the author's reference. The English version is authoritative.
- `latex/`: the LaTeX sources (`brief.tex`; `brief_zh.tex`, built with XeLaTeX and the Noto CJK fonts) and the figures as PDF (`figures/`, Chinese labels in `figures/zh/`).
- `code/make_figures.py`: redraws the figures from data in this repository.
- `code/make_supplement.py`: builds the supplementary data package.
- `supplement/`: the supplementary data package as sent; see `supplement/README.md` and `supplement/MISSING.md`.
- `supplement_addendum/`: added after sending: a draft ADES file of the adopted-orbit astrometry and pointers to the 2019 results; see `supplement_addendum/README.md`.
- `code/make_ades.py`: builds the draft ADES file.

Build:

```
python brief/code/make_figures.py
python brief/code/make_figures.py --lang zh
python brief/code/make_supplement.py --kernel <path to de440s.bsp>
python brief/code/make_ades.py
cd brief/latex && pdflatex brief.tex && pdflatex brief.tex
xelatex brief_zh.tex && xelatex brief_zh.tex
```

The brief is meant to be sent with a separate covering email. It reports no new analysis. Every number in it comes
from the archived analysis in `archive/euclid-ees/` or from `studies/2026-12-11-p1574-identity-precheck/`.
