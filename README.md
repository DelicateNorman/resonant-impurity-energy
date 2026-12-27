# The energy left after collective binding

A fixed impurity can form only one closed-channel molecule at a time. As the dimer becomes shallow, increase the count N of identical noninteracting bath bosons with (N−1)/L tending to a finite positive number, where L is the logarithm of the inverse scaled dimer momentum. Does a finite correction remain after subtracting the leading collective binding energy?

[24-page analysis](proof.pdf) · [text](proof.md) · [research and checks](log.md)

**Estimates for review.** With q = 1/(1+π(N−1)/L), our energy in dimer units is −Nq up to an error bounded below by −O(√N) and above by O(log N). We separately obtain the energy to remove one boson at fixed detuning: q² + O(N^(−1/4)). This still leaves the proposed finite correction undecided. See pages 1–4 for the exact convention, including the molecular probability at the endpoint.

## Finite sector checks

Tested with Python 3.12.3. These programs certify finite comparisons, not an asymptotic expansion.

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 python-flint==0.9.0
OPENBLAS_NUM_THREADS=1 python grid.py
python grid.py --grid 1 50 12 96 --claim -11/10 -99/100
python audit.py
python resolvent.py
```

[grid.py](grid.py) implements pages 19–21. The grid arguments are N, P, K, M: particle count, reciprocal t, reciprocal spacing and number of lower cells. The optional claim is a **strict** rational interval for the energy e_N. For example replacing the two endpoints above with -1 and -0.99 must fail, since the exact single-particle energy is -1. A sparse numerical solver suggests integer vectors. The lower test uses exact row comparisons in all sectors up to N, the upper test evaluates the integer tensor contractions of a conforming trial. The implementation limits counts to 1–3 and enforces size limits. A failed calculation or rejection is inconclusive about any inequality not proved.

[audit.py](audit.py) independently checks the two forms on small labelled grids, summing all edges and integrating products of linear hats by exact cell quadrature. [resolvent.py](resolvent.py) gives tighter N = 2 intervals by enclosing the two-molecule resolvent signs. The printed root estimates use a separate floating integral. The grid and resolvent controls do not require polynomial extrapolation to t = 0.

## Reading and rebuilding

The [78 selected development records](development.jsonl) include source checks, exploratory estimates, code drafts, rejected controls, proof text and revisions. They are excerpts, not a full transcript. Use the final programs here. To regenerate the analysis with Pandoc, TeX Live and the fonts in [layout.tex](layout.tex):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each), including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming, verification and writing.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). The OpenRSI Foundation may archive and redistribute the pinned materials under these terms.
