# The largest inradius of a simplex in a long four-dimensional box

Yitzchak Shmalo, Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and
Engineering, The Hebrew University of Jerusalem.

Zenodo: https://doi.org/10.5281/zenodo.24752233

For L >= 1 let D_L = [-1,1]^3 x [-L,L] and let tau_L be the largest radius of a ball contained in a
four-dimensional simplex that lies in D_L. For L = 1 the box is the cube and tau_1 = 3/(1+2 sqrt 7). We show that
the optimal simplex of the cube stays optimal, after stretching, up to an explicit length L_* = 1.72108...: for
1 <= L <= L_*, tau_L = 6/(sqrt(3+L^-2) + 3 sqrt(6+L^-2) + sqrt(3+4L^-2)), attained by exactly sixteen simplices.
Just beyond L_* one vertex of the optimal simplex starts to slide along an edge of the box, and tau_L gains a term
of second order in L - L_*. For L >= 10 we show tau_L = 1/(3g + sqrt(g^2 + L^-2)) with g = sqrt(3)/4, attained by
exactly eight simplices whose horizontal projection is a regular tetrahedron with one vertex doubled. For every
L >= 1 we determine the largest inradius among simplices whose vertices project to corners of [-1,1]^3; it switches
from the first family to the second at one length L_c = 4.36667..., and it is a lower bound for tau_L. Whether it
equals tau_L for L_* < L < 10 is left open, with numerical evidence that it does.

Contents

- `paper/main.tex`, `paper/main.pdf`: the paper.
- `code/`: the computer checks of Section 9, with their outputs (`*.out`).
  - `enclosures.py`: outward-rounded interval arithmetic on integers at scale 10^20, used by the checks below.
  - `check_short_boxes.py`: Theorem A (corner determinants, the volume bound, the barrier, the Bernstein
    coefficients on the 120 supports and the 338 linear forms).
  - `check_transition.py`: the bracket for L_*, the corner-projection census, the two dual certificates and the
    crossing L_c.
  - `check_repeated_site.py`: the bound for a corner used twice, over all non-regular bases.
  - `check_global_bounds.py`: the constants of the proof of Theorem C and the enclosures of the constants in
    Theorem B.
  - `random_search.py`: the numerical experiment of Remark 8.1. It is not part of any proof.

The checks use only the Python 3 standard library; run each one from the `code` folder, for example
`python check_short_boxes.py`. `random_search.py` needs NumPy and SciPy.

The case L = 1 is the paper "The largest inradius of a simplex in the four-dimensional cube",
https://doi.org/10.5281/zenodo.24708124 (https://github.com/yspennstate/largest-inradius-simplex-four-cube).
