# Area and perimeter rates for Wilson loops in the three-dimensional cyclic Potts gauge model

Yitzchak Shmalo

For the free cyclic Potts gauge model on Z³ with any integer q ≥ 2, we prove that the change from area to perimeter decay of rectangular Wilson loops occurs at the dual of the bulk random-cluster threshold. The negative logarithm of the expectation has a finite positive limit per unit area on one side and per unit perimeter on the other, whenever both side lengths diverge. Above the dual bond threshold we bound the probability of a compatible twist on a torus by comparing averages of Potts spins in adjacent blocks. Below that threshold we compare the probabilities of excluding local obstructions along separated intervals of the boundary.

## Files

- `main.pdf`: the paper.
- `main.tex` and `sec_*.tex`: the source.
- `make_figures.py`: draws the figures into `figures/`.

## Building

```
python3 make_figures.py
pdflatex main.tex
pdflatex main.tex
pdflatex main.tex
```

The figure script needs Python 3 with matplotlib.

Paper: [main.pdf](main.pdf)

DOI: [10.5281/zenodo.25653051](https://doi.org/10.5281/zenodo.25653051)
