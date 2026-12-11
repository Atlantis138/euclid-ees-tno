# Research brief: P1-574

A short research brief for professional astronomers. It covers the Euclid EES slow-mover search and the candidate
TNO P1-574.

- `P1-574_research_brief.pdf`: the brief (4 pages).
- `latex/`: the LaTeX source (`brief.tex`) and the figures as PDF.
- `code/make_figures.py`: redraws the figures from data in this repository.
- `code/make_supplement.py`: builds the supplementary data package.
- `supplement/`: the supplementary data package; see `supplement/README.md` and `supplement/MISSING.md`.

Build:

```
python brief/code/make_figures.py
python brief/code/make_supplement.py --kernel <path to de440s.bsp>
cd brief/latex && pdflatex brief.tex && pdflatex brief.tex
```

The brief is meant to be sent with a separate covering email. It reports no new analysis. Every number in it comes
from the archived analysis in `archive/euclid-ees/` or from `studies/2026-12-11-p1574-identity-precheck/`.
