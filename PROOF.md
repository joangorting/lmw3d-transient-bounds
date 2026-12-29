# What the bounds certify

## Spatial model

See PRIOR_ART.md for the analytic assembly map and the paper for the
equations. Two fluxes and six scaled delayed densities are retained per
cell. Full size is 8·117·R²·L. Reflection across either radial coordinate
axis and exchange of coordinates preserve materials, rods and all boundary
conditions. The signed permutations act transitively on each orbit and
map every face with its length and coefficient to the corresponding face.
Thus assigning each orbit value to all its members satisfies every full
row if it satisfies the representative row. Both implementations count
multiplicities. For R=4, L=40 there are 9720 representative cells, 77760
representative states and 599040 lifted states.

A shared group-g face normal to spacing h contributes
2 D_i D_j (phi_j−phi_i) / ((D_i+D_j) h²). A missing face contributes
−2 D_i phi_i/h². The fast group loses downscatter and the thermal group
gains it. Absorption, fast production and delayed production use the
same active-core rod fraction f = clamp((top−tip)/H,0,1). The motion is affine
between every consecutive pair of required plane crossings. Static
material parameters that enter the face coefficients do not change.
The nine upper rod columns have fixed composition 2 from 180 to 200 cm.
There is no moving overlap there. They have positive production and six
active delayed states. Only composition 4 has identically zero delayed
states. The initial steady state
determines a reciprocal multiplication factor q. Power is the weighted
sum of production divided by the same sum at time zero. Weights are
orbit sizes times cell volume, including the upper rod segments. The
common volume cancels on each uniform mesh.

## Bracketing the static solution

Let M be the two-group loss operator with the initial rods, including
the negative downscatter transfer. Its diagonal blocks are strictly
row-dominant Z-matrices, so their inverses are nonnegative by the
minimum principle. Block substitution gives M inverse nonnegative.
Write F for the initial production map with zero second block and
A(p)=M−pF. At p equal to each proposed q endpoint, the two positive
vectors have anchor 1. Away from the anchor the residual A(p)w is
strictly negative on the first vector and strictly positive on the
second. At the anchor both signs are positive for the low p and both
negative for the high p. Each sign is required strictly, including on
the C++ interval endpoints.

After removing the anchor row and column, the remaining matrix times
the restricted upper witness at the high p is strictly positive.
The omitted column was nonpositive. This holds throughout the bracket
since F is nonnegative. Scaling columns by that vector gives strict
diagonal dominance and a nonnegative inverse. The unique nonanchor
solution with anchor 1 varies continuously in p and lies between the
two endpoint witnesses at each endpoint. Its anchor residual inherits
the strict endpoint signs since the off-diagonal anchor entries are
nonpositive. A zero exists. The lower witness at low p and upper witness
at high p bound the solution throughout, by the same inverse comparison.
The root is positive and M inverse times F maps it to itself divided by p.
Scaling by this vector makes the row sums equal to 1/p, proving that
1/p is the spectral radius. The lifted witnesses give the full solution.

The initial flux and qF times the flux are bounded relative to the
proposed initial values by delta = 2/100000000. Both implementations
verify this with no tolerance on the inequalities.

## Defect and comparison

For each closed piece the paper derives the Bernstein residual of the
affine generator times the path minus the derivative. The derivative
controls in that expression are the degree-five differences multiplied
by six and elevated once. A second elevation accounts for the product
with an affine coefficient. The exact starting and ending time ticks
ensure that no piece crosses a kink. Linear interpolation of F at those
same endpoints gives degree-seven power controls, including the small
change of fast production in composition 2. Comparisons exclude only
the invariant zero delayed coordinates. Every other control is positive.

For the exact normalized-time equation X'=hAX the propagator is
nonnegative. Add a constant multiple of the identity to make all
entries nonnegative, expand the shifted integral equation by iteration
and remove the positive scalar exponential. Boundedness gives convergence
by the exponential series. This proves positivity and comparison for
inhomogeneous differences with nonnegative initial data and forcing.

Let E be the sum of certified piece costs up to a piece end. On the
piece b=1−E_previous−s epsilon stays positive. For the lower barrier
b y the signed defect is b(y'−hAy)−epsilon y, which is nonpositive.
For y/b the sign is reversed after multiplication by b². Initial factors
1−delta and 1+delta stay constant. Chaining at shared endpoints and
using the opposite bounds for the common denominator gives the lower
factor (1−delta)(1−E)/(1+delta) and its reciprocal above. audit.py uses
exact rational operations and rounds lower controls down and upper
controls up. There is no acceptance tolerance added to a residual sign
or to the final checkpoint and width tests.

Faster withdrawal and slower insertion both decrease every overlap.
Relative to composition 1, composition 2 adds absorption and reduces
fast production by 10^(-9) per cm. Thus all generator entries and
nonnegative output weights increase weakly when moving toward the high
corner. For ordered generators A≤B and trajectories X,Y, the difference
Y−X solves the A equation with forcing (B−A)Y≥0 and initial zero.
The denominator is shared. At every real time this proves the corner
bounds for the full speed rectangle without sampling its interior.
The two stops depend on speed. Only the initial heights, starting
times and travel distances are held fixed.

For a maximum, a lower endpoint evaluation gives a lower bound and
the largest upper control gives an upper bound. Exact de Casteljau
subdivision refines intervals that may contain a maximizer. A strict
upper bound below a known lower evaluation is the only exclusion rule.
The time hull retains all surviving intervals. For the speed rectangle
the low peak lower bound and high peak upper bound apply to every
member, even when maximizing times differ. Restricting the two curves
to the union of their knots gives a piecewise common-time bound.
The largest paired control difference bounds its width.

For cusping take C = 10 layers with 20 cm overlap, D = 40 layers with
20 cm overlap and E = 40 layers with 5 cm overlap, all with R=4. Each
letter denotes the peak of its own continuous solution. The two
increments are D−C and E−D. The interval ratio (E−D)/(E−C) uses
opposing positive endpoints. In reverse order, a single 20 cm flux
cell sees the arithmetic mean of four 5 cm volume fractions. Their
sum times 5 cm equals the coarse intersection length at every time,
by disjoint partition of the cell up to endpoints. Both absorption
and production are affine in that fraction. Thus the reverse first
increment is identically zero and the second is E−C. This definition
of reverse projection is part of the experiment.

## Numerical trust boundary

The untrusted proposer uses Radau collocation, a shifted sparse
preconditioner and Krylov iteration. Its convergence tolerances do
not enter acceptance. The initial files contain two binary64 q values
and five length-2n flux vectors (nominal, then two at each endpoint).
A transient spool starts with four little-endian int32 values R,L,H,mode
and one binary64 vector of length 8n. Each subsequent record contains
one int64 end tick and six new vectors. The seventh control is inherited.
Both checkers reconstruct their operators separately. The C++ program
uses an upward-rounded pair of bounds on x and −x, with strict FP flags,
integer-ratio coefficient inputs and floating-point environment tests.
The sanitizer run must reproduce the optimized output byte for byte.

Python runs in isolated mode. FLINT rationals check all static signs,
with an Arb sanity check on reciprocal eigenvalues. Time verification
uses vectorized binary64 intervals. In particular it does not rely
on a pointwise floating residual having a trustworthy sign. Here is
the rounding argument for interval.py. Assume correctly rounded
conversion of the small constants and IEEE nearest arithmetic with
unit roundoff u=2^(-53). All nonzero controls lie between 10^(-16)
and 100. Active controls on one piece vary by at most a factor of two.
Tick spacing, the fixed table and these limits keep nonzero factors
in the normal range. Exact zeros in the fission-free region are preserved.
The argument assumes ordinary sparse products and reductions with no
reassociation that introduces new cancellations.

* Split the action into positive birth/gain and positive loss terms.
  All sums have nonnegative inputs. Face coefficients and diagonal
  sums are converted from exact rationals. A spatial row has at most
  seven off-diagonal terms and a delayed sum has six. A path through
  the two-term production sum, prompt or delayed sum, time and speed
  scaling, and the degree elevation uses fewer than 40 rounding factors
  including conversions. The subtraction from the fast coefficient
  loses less than one part in a million of its magnitude in fuel and
  is exactly zero in composition 4. Two extra factors cover this subtraction.
  The product bound (1+u)^42−1 < 43u also bounds the corresponding
  downward errors. The two q endpoints are exact dyadics.
* The two weighted first differences forming the derivative have total
  absolute size at most six times the current control by the factor-two
  check. Subtraction, integer multiplication and addition cost at most
  20u times that control. Subtracting sink and derivative, applying
  each blend weight and adding the two signed contributions cost less
  than 16u times the blended sum of gain, loss, absolute computed
  derivative and path value, by the triangle inequality. These bounds
  also cover a blend with cancellation. The implemented outward radius
  is 128u times that positive sum before blending. Its construction and
  incorporation use fewer than ten further rounding factors. Even
  allowing for rounding of the bounding magnitudes, 128u dominates
  the preceding error bounds. The last positive division and conversion
  to trillionths are enlarged by a factor 1+10^(-12) and rounded up.
* Power and its denominator each sum at most 9720 positive terms.
  Even sequential summation, division, elevation and scaling together
  use fewer than 20000 rounding factors along numerator and denominator
  paths combined. The relative outward factor 2^(-37) exceeds the
  corresponding error bound including the final expansion. Power
  intervals are then rounded out to integers in units of 10^(-10).

The merger requires raw power endpoints to agree within five units
of 10^(-10) and step costs within 100000 units of 10^(-12).
It keeps the outer hull and larger cost unconditionally. These parity
limits cannot subtract error from a bound. The numerical proof trusts
the compiler, runtime, arithmetic libraries, source transcription,
operator assembly, comparison argument and exact postprocessing.
The released power files alone do not authenticate the hidden state.
Replay regenerates and checks the full state stream.

## Kernel boundary

The Init-only development proves a comparison theorem via a one-sided
Taylor modulus and arbitrarily fine positive Euler walks on short
subintervals. A walk has nonnegative rows of mass at most 1+d and
twice its final accumulated allowance at most 1. In real arithmetic
take d=Kh with K at least one and above all row sums. Choose steps
small enough for nonnegative diagonal Euler entries and blocks of
length at most 1/(4K). Piecewise continuous derivatives supply the
modulus on each closed smooth piece. The proof uses the strengthened
small-block bound to infer x≤0 from 2x≤epsilon for every positive
epsilon. This law has a concrete integer instance. Integers provide
a consistency test for the algebra, not a dense-time analytic model.

polynomialGap combines the Bernstein inequalities and signed barrier
comparison under a supplied differential identity. Other theorems
cover positivity, speed ordering, ordered systems, changing output
weights and homogeneous rational Bernstein evaluation. The numerical
theorems check integer consequences of explicit outward endpoints.
bridge.py ties their statements and the paper tables to summary.json.
Lean does not construct real solutions, instantiate the time covers,
derive the model from the sources, check the binary streams or prove
the floating-point error analysis. The exported declarations are
checked for their permitted dependencies. Lean and its fresh checker
share a kernel. Nanoda and verified con-ron provide two additional
kernel implementations.
