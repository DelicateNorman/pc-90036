# Rechecking the minimum-row reduction

In 1ea2d17 the line using `hi/4` rounded down when converting a real
upper bound to an integer grid endpoint. If, for example, the bound in
grid units is 10.5 then the covering interval needs to extend to 11,
not 10. The original result relied on an unjustified truncation. The
updated verifier uses `(hi+3)/4`, with positive integer hi.

Two complete branch-and-bound runs were performed. The first is the
corrected main verifier. The second retains the sum bound but does not
use the quarter-sum rule, uses 64 slices and 28 decimal places for
square-root enclosures, and enables GCC bounds, signed overflow, shift
and division checks. The underlying analytic reduction is common to both.

| Run | Nodes | Terminal boxes | Maximum depth |
|---|---:|---:|---:|
| [48 slices](../check_output.txt) | 3,041,628,200 | 1,520,814,124 | 81 |
| [64 slices](uncapped64.txt) | 3,338,832,308 | 1,669,416,186 | 78 |

To reproduce the second run, from the repository root, in a temporary copy:

~~~sh
dest=$(mktemp -d)
cp verify.py verify.cpp audit/uncapped64.patch "$dest/"
cd "$dest"
patch -p1 < uncapped64.patch
OMP_NUM_THREADS=36 python3 -I -B verify.py
~~~

For the independent table check, run from the original repository root
with python-flint 0.9.0 installed:

~~~sh
python3 -I -B audit/rounding.py .
~~~

This reads the tables from the actual C++ implementation and checks
their inequalities with 128-bit Arb balls. It verifies all 262,144 cosine
samples, 65,537 inverse brackets and 897,349 row-cap entries. This audit
does not replace the analytical Taylor and covering arguments in the paper.
