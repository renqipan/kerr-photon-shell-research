# Positive refinements, midpoint certification, and scope

## Whole-domain budgets retain every old exclusion

Each main-domain charge or fallback rectangle contains all unresolved
single-order rays in that rectangle. Split its label interval into two
children and recompute a necessary-width tube on each child. The finite-time
monotonicity theorem includes the zero-width closure. If the certified
upper count at $W$ is below $n-1$, no ray of this order can occur above $W$.
Both children include every width below their certified cap. Their positive
geometric upper bounds add, and the smaller of that sum and the old parent
upper bound is retained. A failed refinement retains the parent.

The same construction applies to the complete radial-label complement,
with both signs included in its area kernel. Main rectangles use a
single-sign kernel. Mixing these factors would invalidate the budget.
Old unresolved rectangles, all domain-boundary crossings, and old exclusion
certificates are retained. New lower bounds are not inferred from an upper
bound improvement. Existing certified positive lower bounds remain in use.

For low orders, $N\ge n-1$ may remain too weak even on a fine label mesh.
Cases 0, 1, and 4 therefore resume their full two-dimensional complement
partitions instead of replacing them by the less sharp tube bound. All
crossing boxes remain charged in full, and the analytic zero-width strip
is retained.

Arb's human-readable interval strings may slightly enlarge a radius when
parsed. New tube replay inputs therefore also store the exact binary
midpoint and radius as integer mantissa/exponent pairs. This permits a
replay of the actual interval used in the exclusion proof.
The public Arb constructor can itself enlarge a saved radius by one
magnitude ulp. The decoder verifies exact midpoint and radius recovery,
including that case. Historical text boxes may also extend beyond the
physical $\eta_c\ge0$ shell; radial-tail children are intersected with its
known endpoints before applying the monotonicity theorem. Every new input
box is checked against the complete certified monotonicity domain.

## Cap-functional refinement

The original stage-11 cap functional, including its midpoint and both
signed-variation terms, remains the target. The azimuthal-average integral
is refined simultaneously. A priority queue uses both enclosure widths.
Every selected leaf is split into two complete children and evaluated
using the actual Kerr kernels. The parent pointwise bound, scaled by the
exact dyadic measure, is also a valid bound on either child, so the
intersection can only improve the enclosure. Failure retains the parent.

The common-partition intersection of historical certificates alone produced
no material improvement. It is retained as a negative diagnostic. New
improvements are attributed to new kernel evaluations, not to changing
the selected interval or hiding a wide block.

## Original geometric midpoint functional

For the exact canonical critical event chart, define

$$
A^e(Z,t)=\frac12\sum_\sigma[A_\sigma(Z,t)+A_\sigma(Z,1-t)],
\qquad
M_D=\int_D\sum_\sigma A_\sigma(Z,1/2)\,dZ.
$$

The integral certified here is the absolute-deviation functional

$$
E_{{\rm mid},D}
=\int_D\int_0^1|A^e(Z,t)-A^e(Z,1/2)|\,dt\,dZ.
$$

It is not the half-width of an area interval. Reflecting $t\mapsto1-t$
allows integration over $[0,1/2]$ with factor two. Both polar signs are
combined before taking the absolute value. Each local root rectangle is
proved to intersect the canonical event chart; positive lower and upper
event-derivative bounds then enclose

$$
A_\sigma=G_\sigma w/[-E_{\log w}].
$$

The practical reference-moment lower bound is conservative, so its interval
alone may prevent a sharp certificate even after label refinement.
If a local trial fails, the entire cell is retained using the independently
certified canonical density majorant. A certified small tail contribution
may use the same majorant immediately. No target tolerance is substituted
for an actual enclosure, and tiny contributions are included rather than
set to zero.

For the critical benchmark, the stage-11 complete outside-strip certificate
has zero charged residual rectangles. Its canonical strip component thus
accounts for the complete declared main. Consequently

$$
|\Omega_n-M_D|\le E_{{\rm mid},D}+T_D.
$$

If $M_D\in[M_L,M_U]$, the numerical point predictor $(M_L+M_U)/2$ has the
additional enclosure uncertainty $(M_U-M_L)/2$. This must be included when
reporting that point predictor's error, rather than the error of the exact
functional $M_D$.

Other cases would need an additional unresolved-component budget unless
they too exclude every extra component. This stage does not assert that
property for all 103 cases.

## A geometric tail is not a bound on the original BV functional

The full-shell discrepancy between an indicator and its azimuthal average
is bounded by the main-domain BV budget plus the entire complementary
geometric area. This is an exact finite-parameter statement, recorded in
`uniform_remainder.md`. It does not certify the original BV functional on
the complement.

There is a substantive logical obstacle: area alone cannot bound a
functional containing $1/\Phi_t$ and its derivatives. For example, on a
finite interval a positive constant density and
$\Phi(t)=(t-t_*)^2$ have finite geometric area, whereas $A/\Phi_t$ has a
pole at $t_*$. The original variation expression is not integrable across
that stationary point without a different argument. This example does not
assert the existence of such a point for the Kerr cases in the archive.
It establishes why a small geometric complement is insufficient proof.
The complement requires certified phase-sign partitions or a method that
handles stationary phases directly.

The full-shell midpoint functional likewise cannot be bounded merely by
its complementary area: a value at one phase need not be controlled by an
integral over phase. The hybrid predictor $M_D$ and its complete geometric
tail budget avoid making that unsupported identification.
