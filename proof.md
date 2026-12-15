# A common-tilt obstruction for four Michelson interferometers

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal contributions (50% each), research supervision and computational resources.
Research and writing assisted by OpenAI Codex (gpt-6.3-astra xhigh).

## Result

**Theorem.** For four equal-noise L-shaped interferometers in the
long-wavelength normalization of [PC-90036](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90036),

$$
                        m_* < \frac{21}{50}=0.420 .
$$

Here each detector is $D_i=(a_i a_i^\top-b_i b_i^\top)/2$ for orthonormal
arms, and $m$ is the minimum, over all sky directions, of the smaller
singular value of the four-by-two response in a Frobenius-orthonormal
tensor polarization basis. The supremum $m_*$ is over the arm orientations.

This is a **partial result** on the problem proposed by Hollenbeck [1].
Huang [2] certified a lower bound $0.406951$ and a strict upper bound
$1/\sqrt5$. The upper bound was tightened to $0.435$ by Li [3] and to
$0.430$ by Asagiri [4]. The new result removes $10000/23049$ of the
last interval's width. Neither the exact value nor the maximizers are
claimed here.

We use the kernel and moment reductions of [2–4], in particular [4]'s
row estimates, and develop a different exclusion step. We measure the
angular positions by **half the phase of the in-plane quadrupole**. This
leaves the fourth harmonic free of the individual determinant correction.
The common kernel tilt both restricts all four corrections and displaces
a disk containing the fourth harmonic. A finite covering argument then
uses linear combinations of three moment tests, preserving their shared
dependence on each row's energy and two angles. The accompanying programs
check the finite part with integer and rational inequalities.

## Kernel, transverse tests and loads

Below is a self-contained derivation of the input bounds from [2–4].
Let $s=(21/50)^2$, $a=4s$, $T=2-10s$. Assume $m^2\ge s$.
The minimum defining $m^2$ is equivalently that of
$\sum_i\langle D_i,H\rangle^2$ over unit singular real symmetric traceless
$H$: each such $H$ annihilates a possible propagation direction and
every allowed polarization tensor is singular. Compactness of the test
set gives continuity in the detectors. The arm space is compact as well,
so excluding $m^2\ge s$ suffices for a **strict** upper bound.

The response from the five-dimensional tensor space to four coordinates
has a kernel. It contains no nonzero singular matrix under the hypothesis.
If the kernel had dimension at least two, oddness of the determinant on
its connected unit sphere would contradict this. In coordinates

$$
M(x,y,p,q,d)=\frac{1}{\sqrt2}
\begin{pmatrix} d+x&y&p\\ y&d-x&q\\ p&q&-2d\end{pmatrix},
\qquad \|M\|_F^2=x^2+y^2+p^2+q^2+3d^2,
$$

diagonalization, ordering and scaling therefore give a kernel generator
$K=M(-3l,0,0,0,1)$ with $0\le l<1/3$. Write the rows of $U,V$ as
$u_i=(x_i,y_i)$ and $v_i=(p_i,q_i)$ for the four detectors, $i=0,1,2,3$.
Set $h_i=|v_i|^2$ and $r_i^2=|u_i|^2$. Then

$$
d_i=l x_i,\quad r_i^2+h_i+3d_i^2=1/2,
\quad A=U^\top U,\quad B=V^\top V,\quad C=U^\top V.
$$

For tests with $d=0$ we have $\|Uu+Vv\|^2\ge s|v|^2$ for arbitrary
$u,v$: add a real multiple of $K$ to make the test singular (a cubic with
nonzero leading coefficient). This leaves the response and $v$ unchanged.

Put $w=(\cos t,\sin t)$, $z=(\cos 2t,\sin 2t)$ and $f=z+3l(1,0)$.
The tests $(u,v,d)=(\lambda z,\mu w,\lambda)$ annihilate the
in-plane vector perpendicular to $w$, so comparison for all
$\lambda,\mu$ gives

$$
 f^\top Af\ge a,\quad E=B-sI\succeq0,\qquad
 (f^\top Cw)^2\le (f^\top Af-a)(w^\top Ew).
\tag{1}
$$

Each line through the origin meets the circle of $f$ at distances
whose product is $1-9l^2$. The shorter is at most one, so $A\succeq aI$.
Set

$$
\beta=\operatorname{tr}E,\quad D=T-\beta,\quad
\alpha=\operatorname{tr}A-2a=D-3l^2 A_{11}.
$$

Thus $0\le\beta\le T$ and $\|A\|_{\rm op}\le a+D$. Using
$z=(-1,0)$ and then averaging $z=(-1,\pm1)/\sqrt2$ gives

$$
 A_{11}\ge a/(1-3l)^2,\qquad
 D\ge (6\sqrt2\,l-18l^2)A_{11}\ge6\sqrt2\,a l(1+3l).
\tag{2}
$$

The last inequality follows from
$(1-3l)^2(1+3l)\le1-3l\le1-3l/\sqrt2$.

## Controlling the mixed block and individual energies

As in [4], write $X,Y$ for the two rows of $C$, $X^*=(X_1,-X_2)$ and
$J(x,y)=(-y,x)$. The matrix $C'$ with rows $X+3lX^*,Y+3lJX^*$
satisfies $z^\top C'w=f^\top Cw$ by the angle addition identities.
The uniform average of $(z^\top C'w)^2$ is $\|C'\|_F^2/4$ because
the oscillating entries of $zz^\top$ and $ww^\top$ have different
frequencies. Also
$\langle z(w^\top Ew)\rangle=(E_{11}-E_{22},2E_{12})/4$
has norm at most $\beta/4$. On averaging (1) this gives

$$
\|C'\|_F^2\le\beta\big[\alpha+18l^2 A_{11}+6l\|A\|_{\rm op}\big],
\qquad
\|C\|_F\le
\frac{\sqrt{\beta[D+(6l+18l^2)(a+D)]}}{1-3.63l}.
\tag{3}
$$

Indeed $\langle C',C\rangle_F\ge\|C\|_F^2-3l(|X|^2+|X||Y|)$,
and $3(1+\sqrt2)/2<3.63$. Positivity of the denominator is checked using
(2). In the following let $c$ be an upper bound from (3).

For $P_U=UA^{-1}U^\top$ and $Q_U=I-P_U$, minimizing $\|Uu+Vv\|^2$
over $u$ gives $V^\top Q_U V\succeq sI$. As $Q_U$ has rank two,
$Q_U VV^\top Q_U\succeq sQ_U$. Subtracting the row of
$P_U V=UA^{-1}C$ yields

$$
 \sqrt{h_i}\ge \sqrt{s(1-r_i^2/a)}-c r_i/a .
\tag{4}
$$

For $\mathcal V=\sum_i(h_i-\operatorname{tr}B/4)^2$ we use

$$
 \sqrt{\mathcal V}\le
 \tfrac43\sqrt{\beta^2+\alpha^2/16+c^2/2-(\beta+\alpha/4)^2/4}
 +l^2 A_{11}.
\tag{5}
$$

To verify this, put $L=VV^\top+UU^\top/4-sI_4$. Expanding the square
gives $\|L\|_F^2=\|E\|_F^2+\|A-aI\|_F^2/16+\|C\|_F^2/2$.
The first two squared norms are at most $\beta^2,\alpha^2$ by positivity.
Subtract $(\operatorname{tr}L)I_4/4$ and use
$L_{ii}=3(h_i-d_i^2)/4+1/8-s$ and $\sum_i d_i^2=l^2 A_{11}$.
The centered diagonal norm cannot exceed the centered matrix norm.
Also $|h_i-\operatorname{tr}B/4|\le\sqrt{3\mathcal V/4}$ by the zero
sum of the deviations.

## Half angles and the translated disk

The preprocessing below ensures $0.001<h_i<0.4$; also
$r_i^2\ge(1/2-h_i)/(1+3l^2)>0$. Identify two-component rows with complex
numbers. Write

$$
 u_i=\mathrm i\,r_i e^{2\mathrm i\psi_i},\qquad
 v_i=\sqrt{h_i}\, e^{\mathrm i(\psi_i+\eta_i)}.
$$

Changing the sign of a detector preserves sensitivity and amounts to
exchanging its arms. This adds $\pi/2$ to $\psi_i$ modulo $\pi$ and
$\pi/2$ to $\eta_i$ modulo $\pi$. Choosing the sign and the representative
of $\psi_i$ thus permits $|\eta_i|\le\pi/4$.
Put $y_i'=\psi_i-\psi_0$ modulo $2\pi$, and $\chi=2\psi_0$ modulo
$2\pi$. In this section and the code denote $y_i'$ by $z_i$ (different
from the test vector $z$ above).

The singularity of each detector gives
$\operatorname{Re}(u_i\bar v_i^2)=d_i(h_i-2r_i^2+2d_i^2)$.
Since $x_i=-r_i\sin(2z_i+\chi)$, it follows exactly that

$$
 \sin(2\eta_i)=l\,\frac{1-3h_i-8d_i^2}{h_i}\,\sin(2z_i+\chi).
\tag{6}
$$

The tilt $l$ and phase $\chi$ are **common** to all four equations.
The verification uses $0\le8d_i^2\le4l^2$.

Use the four complex moments (here $J_0(h)=\sqrt{h(1/2-h)}$):

$$
\begin{aligned}
 M_4 &= \sum_i(1/2-h_i)e^{4\mathrm i z_i},&
 M_2 &= \sum_i h_i e^{2\mathrm i(z_i+\eta_i)},\\
 M_1 &= \sum_i J_0(h_i)e^{\mathrm i(z_i-\eta_i)},&
 M_3 &= \sum_i J_0(h_i)e^{\mathrm i(3z_i+\eta_i)}.
\end{aligned}
$$

The necessary conditions used for the search are

$$
\begin{aligned}
 |M_4+6al e^{-2\mathrm i\chi}|&\le D-6al,\\
 |M_2|&\le\beta,\\
 \sqrt{|M_1|^2+|M_3|^2}&\le
 \sqrt2\left[c+\tfrac32 l^2\sqrt{(2a+D)(2s+\beta)}\right].
\end{aligned}
\tag{7}
$$

**Proof of the first inequality.** Increase each $r_i$ to $\sqrt{1/2-h_i}$
without changing its phase. The new Gram matrix $\widetilde A\succeq A$
has trace $2a+D$ and complex anisotropy
$\widetilde A_{11}-\widetilde A_{22}+2\mathrm i\widetilde A_{12}
=-e^{2\mathrm i\chi} M_4$. In an arbitrary direction $n=(\cos t,\sin t)$
the shorter of the two distances to the circle of $f$ is
$\sqrt{1-9l^2\sin^2t}-3l|\cos t|\le1-3l|\cos t|$. By (1),

$$
n^\top\widetilde A n\ge a(1-3l|\cos t|)^{-2}
\ge a+6al\cos^2 t.
$$

Expanding the left side gives
$\operatorname{Re}[(e^{2\mathrm i\chi}M_4+6al)e^{-2\mathrm i t}]
\le D-6al$ for every $t$, as required. In particular $|M_4|\le D$.
Replacing $6al$ on both sides by a smaller nonnegative number also gives
a valid disk by the triangle inequality.

**Other two inequalities.** The second follows from the anisotropy of
$B-sI$. The modified mixed matrix $\widetilde C=\widetilde U^\top V$
satisfies $2\|\widetilde C\|_F^2=|M_1|^2+|M_3|^2$, by expanding
$\sum_i\tilde u_i\bar v_i$ and $\sum_i\tilde u_i v_i$. The increase in
$r_i$ is at most $3l^2 r_i/2$ because $d_i^2\le l^2r_i^2$. Therefore
$\|\widetilde C-C\|_F\le(3l^2/2)\sqrt{\operatorname{tr} A\operatorname{tr} B}$,
giving the last bound.

**Symmetry quotient.** Choose row zero with the least $h_i$, and order
the other rows by $0=z_0\le z_1\le z_2\le z_3\le 2\pi$.
Negating $(z_i,\eta_i,\chi)$ preserves (6) and conjugates the moments
in (7). Thus we can take $z_1+z_3\le2\pi$, reversing the order of the
last three indices after reflection if needed. In a tie at zero it is
permissible to represent its negative as $2\pi$. Endpoints are included.

## The covering argument

The programs prove that no rows can meet (2)–(7) with the stated
symmetries. This section details the checks so the arithmetic can be
audited without trusting any floating point optimization.

**Slices.** The Python driver covers $[0,T]$ by 48 equal closed intervals
$[L,R]$ for $\beta$. For each use $D_+=T-L$, $b_-=2s+L$,
$b_+=2s+R$, $A_+=a+D_+$. Invert
$l(1+3l)\le D_+/(6\sqrt2\,a)$ upwards to obtain $\bar l$.
Use $R,D_+,\bar l$ in (3) for a bound $c$. In (5) use the same
upper endpoints, $\alpha\le D_+$ and the nonnegative lower bound
$L+(T-R-3\bar l^2 A_+)/4$ in the subtracted square. This bounds
$\mathcal V$ and hence every $h_i$. Improve the lower bound six times
using (4), substituting $1/2-h_{\rm low}$ for $r_i^2$ and squaring the
positive part of the lower estimate. All square roots in these steps
are enclosed by integer square root on a grid of spacing $10^{-16}$.

**Coordinates.** The integer scales are $H=2^{16}$ for $h_i$, $P=2^{17}$
units per full turn for $z_i,\eta_i,\chi$, 64 units for $l/\bar l$,
and $Q=2^{23}$ for ordinary fixed-point values. The initial box is
the above common row interval rounded outwards, $z_0=0$, the other
$z_i,\chi$ in a full turn, $|\eta_i|\le\pi/4$, $0\le l/\bar l\le1$.
Every split includes the split point on both sides. Angles are in
radians in the formulas below.

**Contraction of boxes.** The verifier intersects with ordering and
the interval for $\sum h_i$. If $b$ is the integer upper endpoint for
$H\sum h_i$, then $H h_0\le b/4$ because row zero has the smallest energy.
The coordinates are continuous. The integer upper endpoint must therefore
be $\lceil b/4\rceil$ or larger, even though the grid indices are integers.
It lower bounds $16 H^2\mathcal V$
by summing the squared distances from the intervals for $4Hh_i$
to that for $H\sum h_i$. It also uses the following cap for $h_i$
in $[h_-,h_+]$, with $h_{\rm high}$ the common upper bound:

$$
 |\sin(2\eta_i)|\le
 \bar l\max(1/h_- -3,\; 3-(1-4\bar l^2)/h_{\rm high},\;0).
$$

The cap is nonincreasing in $h_-$, so its angular endpoint can be
tabulated by a decreasing scan. For finer boxes, enclose the common
coefficient $l$ using the interval of $l/\bar l$ and the upward rounded
$\bar l$ (subtract one unit for the lower endpoint). Enclose the other
factor of (6) using
$[(1-4l_{\rm hi}^2)/h_+-3,\;1/h_--3]$. Multiply the two intervals
and the sine interval of $2z_i+\chi$, then invert on the monotone
branch $[-\pi/2,\pi/2]$ for $2\eta_i$. The sine range test includes
all extrema inside the interval. Both direct cap and inverse lookup use
outward bounds, including at $\pm1$.

## Separating functionals

For the three groups $M_4,M_2,(M_1,M_3)$ choose real witness vectors
$W_g$ of dimensions 2, 2 and 4 respectively, each of Euclidean norm
at most 1. Complex numbers are read as pairs of real coordinates.
The verifier suggests directions from the moments at the box center.
They are rounded to integer multiples of $1/Q$ and their squared norm
is checked exactly. The last group uses a single length bound for both
complex numbers.

Write $R_g$ for the outward upper bounds in (7), with the following
adjustment in group 0. Let $q$ be the lower bound on $6al$ from
the left index of the tilt interval, and let $p$ be a lower bound
on $W_0\cdot e^{-2\mathrm i\chi}$ from the angular midpoint and the
Lipschitz constant 2. The first inequality in (7) implies

$$
 W_0\cdot M_4\ \le\ D_+ - \max(0,q(1+p)).
$$

This is the adjusted $R_0$; $R_1$ uses $R$, and $R_2$ uses the upper
tilt index in the last bound of (7), including in $c$. For any
nonnegative weights $p_g\le1$, a strict lower bound

$$
    \sum_g p_g W_g\cdot M_{(g)}-\sum_g p_g R_g >0,
    \qquad M_{(g)}=M_4,\ M_2,\ (M_1,M_3)
\tag{8}
$$

therefore excludes the entire box. The weights and the split strategy
may be arbitrary. Below, the subscripts $4,2,1,3$ denote harmonic
orders, in that order, rather than array indices.

**Single-group test.** Write $n(\theta)=(\cos\theta,\sin\theta)$.
Each row gives four phases $4z,2(z+\eta),z-\eta,3z+\eta$.
If the respective angular half widths in the two coordinates are
$Z,E$, the phase errors are bounded by $b_j=4Z,2(Z+E),Z+E,3Z+E$.
For a component vector $w$ of the witness and midpoint phase $\theta_0$
let $A_j=w\cdot n(\theta_0)$, $B_j=w\cdot n'(\theta_0)$. Taylor's
theorem lower bounds $w\cdot n(\theta)$ by
$\max(-|w|,A_j-b_j|B_j|-b_j^2 |w|/2)$. Use the endpoint of the
amplitude interval giving the smaller product. In the joint group
first add the two lower bounds, then multiply by the common amplitude.
The minimum of $J_0$ is at an endpoint and its maximum is at the point
nearest $1/4$.

**Mixed test.** Absorb the corresponding $p_g$ into each $A_j,B_j$.
Put $F_j=A_j-p_g b_j^2/2$. For one row and $j_0=J_0(h)$, expanding
all four contributions before bounding the shared angular increments
gives the following lower bound:

$$
\begin{aligned}
 &(1/2-h)F_4+hF_2+j_0(F_1+F_3)\\
 &\quad-Z\,|4(1/2-h)B_4+2hB_2+j_0(B_1+3B_3)|\\
 &\quad-E\,|2hB_2+j_0(-B_1+B_3)|.
\end{aligned}
\tag{9}
$$

This is concave in $(h,j_0)$. The graph over any row interval lies
between the chord of $J_0$ and its tangent at the midpoint $u$, by
concavity. The tangent evaluated at $h$ equals
$[(u+h)/4-uh]/J_0(u)$. Thus it suffices to test (9) at four corners:
the two endpoints in $h$ with the lower chord endpoint rounded down
and the tangent endpoint rounded up. This keeps the amplitude
correlation even when the minimizing corner is different for each row.
Sum the four row minima, then subtract the right side of (8).
Only a strict positive difference prunes.

## Arithmetic audit

The proof uses the supplied Python driver and C++ checker together.
In particular the C++ program expects the slice table **generated by
the driver**, not arbitrary user-supplied bounds.

**Trigonometry.** Table indices represent multiples of $\pi/P$;
midpoints of integer angle intervals therefore need no rounding.
Put $S=2^{30}$. The constant $1686629713$ is $\lfloor S\pi/2\rfloor$.
For instance, $3.14159265358<\pi<3.14159265360$ follows from
$\pi/4=4\arctan(1/5)-\arctan(1/239)$ by the first ten terms of
each alternating series with its next-term bound. This identity follows
by taking tangents and checking the quadrant. We also use $\pi<355/113$
for upper bounds on angular radii.

In the first quadrant the truncated argument differs from the true one
by less than $2/S$. The integer square scaled back by $S$ loses less
than $1/S$ more in the squared argument; $\cos\sqrt{x}$ is
$1/2$-Lipschitz for $x\ge0$. The degree-20 cosine polynomial has
remainder at most $1.58^{22}/22!$. At each Horner step the product
division followed by a division by $2k(2k-1)$ loses less than $1/S$
(the nested floors combine). The accumulated error is at most
$\sum_{j=0}^9 1.58^{2j}/(2j)!\,/S<3/S$. The final conversion to
scale $Q$ loses at most $1/Q$. Together these are less than $2/Q$;
exact reflections and quarter-turn shifts give the same bound for all
sines and cosines.

The inverse tables scan the first octant in $\eta$. For a requested
nonnegative sine upper bound rounded up in units of $1/H$, the scan
returns a grid point at which the lower sine bound is strictly larger,
or the full endpoint. For a nonnegative lower bound rounded down it
returns a grid point with smaller upper sine bound, or zero. Negative
bounds use oddness. No step assumes a bounded derivative of arcsine.

**Fixed-point allowances.** Write one unit for $1/Q$. The operation
$\mathrm{mul}(x,y)$ truncates the product at this scale toward zero;
the error is less than one unit. All signs in the interval products
for (6) are covered by taking the minimum and maximum of the four corner
products and subtracting or adding one unit. In particular the code
uses $4\lfloor Ql_{\rm hi}^2\rfloor+4$ in fixed-point units as an upper
bound for $8d_i^2$.

- The two-component midpoint dot products $A_j,B_j$ each have error
  at most five units: at most four from the table and one from division.
  This applies to the midpoint projection in the translated disk too.
  The code only subtracts a nonnegative, downward-rounded improvement
  from the original radius.
- In the single-group test, $\lfloor Qb_j^2\rfloor+1$ bounds the scaled
  square from above. Each subtracted positive product is rounded up
  with one extra unit, including after division by two. The alternative
  $-|w|$ uses an upper square root.
- In the mixed test, scaling by a weight costs one further unit, giving
  six units for values and derivatives. The code subtracts six units
  in each value and rounds its Taylor penalty upwards. For the derivative
  combinations in (9), each amplitude is at most two at the tested
  corners (checked also for the upper tangent). After multiplication
  this costs at most $2\cdot6+1=13$ units per coefficient. The absolute
  coefficient sums are $4+2+1+3=10$ and $2+1+1=4$, so the extra
  160 units inside each absolute-value penalty suffice. Chord endpoints
  use lower integer square roots and the tangent divides its nonnegative
  numerator by a positive lower square root and rounds up.
- The corner products and the final comparisons for (8) use scale
  $Q^2$ with no further divisions. A proposed integer square root is
  always verified by consecutive integer squares. Floating arithmetic
  otherwise proposes directions and weights only. A different proposal
  can change the size of a tree, never license an invalid exclusion.

**Ranges and termination.** Signed 64-bit arithmetic suffices. In the
trigonometric recurrence $t<1.58S$ and the checked factors lie between
zero and $S$, so the products are below $2.5S^2$. In the box checks
$Q^2=2^{46}$. For example the four phase radii are below 13 radians,
the scaled Taylor penalties below $90Q$, and each amplitude below
$2Q$. Using these bounds, even the absolute sum of the four corner
expressions and the radius terms is below $5000Q^2$. The factor in
(6) before multiplication by $l$ is below 1100 in magnitude because
each lower grid endpoint exceeds $0.001-1/H$; products with the
sine and tilt bounds also fit. Grid index sums, scaled variances and
the separate table products are smaller than these limits. The search
fails if an unresolved box cannot be split or the depth guard is
reached. No such condition is counted as an exclusion.

The initial slices cover all of $[0,T]$. Each surviving box is replaced
by two closed children whose union covers it. The program accepts only
after every leaf in every slice has been excluded. Consequently no
network attains the threshold. Compactness, as discussed at the start,
then proves the theorem.

## Prior work used

1. Jacob Hollenbeck, [PC-90036 proposal #726](https://github.com/OpenRSI-Foundation/physics-commons/issues/726).
2. Xiao Huang, [#877](https://github.com/OpenRSI-Foundation/physics-commons/issues/877),
   [proof and rational construction](https://github.com/xiaohuang-6/pc-90036-four-detector-maximin/tree/e406edb939eb7031239597d9db28e30fd7d2036e).
3. Wentao Li, [#932](https://github.com/OpenRSI-Foundation/physics-commons/issues/932),
   [Fourier tests and angular subdivision](https://github.com/21iridescent/pc-90036-gw-upper-bound/blob/7b02d6ce41db51872281ffa89a5a15ca06a87c0e/proof.md).
4. Ren Asagiri, [#960](https://github.com/OpenRSI-Foundation/physics-commons/issues/960),
   [kernel, mixed block and row estimates](https://github.com/renasagiri/pc90036-gw4-maximin-upper-bound/blob/bdf89c30110c0a27411030437b4de0731530f86b/Proof.md).

The programs here implement the new exclusion argument. For the
sharpest known lower bound we rely on [2], not on its floating point
candidate. There is no claim of formal proof-assistant verification.
