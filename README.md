# Quasipolynomial ground-state construction

`main.pdf` is the manuscript; `main.tex` is its source. The claimed bound is deterministic `exp(O(log^5 N))` bit time for fixed promises, not polynomial time. The output convention is a rational complex MPS times one exact normalization scalar. The proof uses the published one-cut entropy area law. It does not require a gap for any restriction of the input Hamiltonian.

The key steps are the ordered circuit recursion (Lemma 2), phase-independent filtering (Section 2), and dimension reduction by exterior matrix guesses (Lemma 3). Section 4 gives the tree algorithm and rational arithmetic bounds. Constants in the dimension reduction can be very large; this is an asymptotic construction.

Run `python3 verify.py` with Python 3.9 or newer and `sha256sum -c SHA256SUMS` from this directory. The dependency-free checks compare a recursive circuit expansion to an independent dense calculation using exact fractions, and test filtering and energy estimates. They are not a full implementation or a proof checker. To rebuild, run `pdflatex -halt-on-error main.tex` twice. The manifest covers the distributed files, not a timestamped rebuild.
