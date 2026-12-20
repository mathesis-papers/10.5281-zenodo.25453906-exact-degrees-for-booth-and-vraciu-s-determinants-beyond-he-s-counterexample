Exact degrees for Booth and Vraciu’s determinants beyond He’s counterexample
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Run tectonic note.tex with Tectonic 0.17.0 and its standard TeX bundle.
Alternatively run pdflatex note.tex twice. The bibliography is inline.

Run python3 verify.py with Python 3.8 or newer and the standard library.
It evaluates the matrices of (10) and (11) in arXiv:2612.00554v1 by
fraction-free integer elimination. A degree bound is obtained by summing
the largest entry degrees in each row, using zero for constant entries.
For bound b the values at 0 through b determine all successive forward
differences at zero. The highest nonzero order equals the degree since a
difference of a nonconstant polynomial lowers its degree by exactly one.

The check covers both parities of the 35 triples in (12) with K <= 5,
all 80 triples with K,a >= 1, K+a <= L <= 9 and L > 2K, and (5,11,5).
It compares the signed leading coefficient with the highest nonzero
difference divided by its order factorial. If all differences vanish,
the polynomial is zero. A nonzero constant has degree zero.
Expected degrees are 43 at (4,7,2), 83 at (5,10,5) and
101 at (5,11,5). The order-83 differences at zero for (5,10,5) are
375536 and 624467 modulo 1000003, in parity order. Theorem 1 is proved
in the text. The linked Lean theorem proves the universal prediction
false using the parity-zero difference.
