# Reproducible certification of single-order phase functionals near the Kerr photon shell

Internal manuscript revision, stage 26, 2026-11-27. External review is
deferred.

## Abstract

Finite-width, single-order lensing calculations require control of event
roots, physical-domain omissions and phase-dependent labels in addition
to accurate geodesic evaluation. We formulate an original absolute
midpoint-deviation functional for geometric phase density and enclose it
using complete event strips, positive kernel derivatives, phase-weighted
Peano bounds and separately certified midpoint traces. Auxiliary charts
charge positive masses without assuming invariance of the absolute
functional under a phase-dependent relabeling. A stationary-safe hybrid
budget extends a finite circular-cap estimate beyond its positive-velocity
variation domain. In a critical benchmark the full-shell original
functional is at most 2.474164105459e-10 sr, or 1.551351e+0 percent of a
positive geometric lower bound. Nine finite shells are complete,
including order seven at $75^\circ$ and $85^\circ$. All 103 declared
physical mains are included, with 94 shell complements open.
The error statements distinguish geometric accuracy from finite-source
precision and the numerical audit from external mathematical review.

## 1. Background and question

Kerr separation and elliptic null-geodesic solutions are established
background. Pan and He's construction [1] provides the parent research
setting. Analytic high-order lensing [2] and universal subring structure
[3] describe exponential image accumulation. The near-extremal screen
limit and critical inclination occur in [4]. These are not new claims
of the present work.

Our question is how to obtain a complete, reviewable finite certificate
for a single-order geometric calculation. A small quadrature residual on
sampled rays does not show that every phase is enclosed, that a visible
edge is charged, or that an isolated midpoint trace is small outside the
main region. A phase-dependent label change can alter the absolute
phase functional while preserving total area.
We keep the original reference label and charge auxiliary interfaces
through positive masses.

The source and observer radii remain fixed. We include no emissivity,
absorption, redshift-weighted flux or moving-source model. A static cap
provides a geometric selection mask. The analytic companion's uniform
geometric expansion is a separate result with a very small threshold,
not an interpretation of practical-spin source precision.

## 2. Physical coordinates and event density

Use mass units $M=1$, $a=\sqrt{1-\kappa^2}$, $x=r_c-1>0$,
$z=\kappa^2/x^2$ and $h=x+z$. The critical constants are

$$
\ell_c=\frac{2-x^2+\kappa^2+2\kappa^2/x}{a},\qquad
q_c=\frac{(1+x)^3(3-x-4z)}{1-\kappa^2}.
$$

For $0<w\le0.01$, define

$$
\ell=\ell_c+\frac{w\sqrt{1+x}(2-x)}{2a},\qquad
q=q_c\left(1+\frac{wx}{2(1+x)^{3/2}}\right)^2.
$$

The physical shell considered here has $q_c\ge0$. Its radial potential
is $\mathcal R(r)=(r^2+a^2-a\ell)^2-\Delta_r[q+(\ell-a)^2]$,
$\Delta_r=(r-1)^2-\kappa^2$, and the observer potential is
$\Theta_i=q+a^2\cos^2i-\ell^2\cot^2i$. The actual outer turning branch
and both finite radial legs, to radii 10 and 30, are retained.

Write $T=2K(m)/\sqrt W$ for the half-polar period and $\Lambda$
for the two-leg radial Mino time. The initial phases obey
$q_-\in[0,1/2]$, $q_+=1-q_-\in[1/2,1]$. With $v=\log w$,

$$
E_\sigma=\Lambda/T+q_\sigma
=n+\mathbf1_{\sigma=+}-\frac12+t,\qquad 0\le t\le1.
$$

The integer event index differs from the fractional full-polar-orbit
number used in [2], where the full polar period is $2T$.
At critical inclination use $b=\kappa^{1/3}$ and the physical
reference $Z=\sqrt{\Theta_i}/b$. Its cancelled screen Jacobian is
regular at $Z=0$. Ordinary-inclination cases preserve their native
reference $u=\log(x/b^2)$.

The density $\rho(y,t)$ is the positive screen measure pushed through
the event equation, summed over all physical roots and zero-extended
outside support. A root contribution is $P(y,w)w/(-E_v)$ on a
certified negative event branch. Source-azimuth stationary points are
distinct from the event-clock denominator.

## 3. Original functional and two elementary bounds

For a case's fixed original reference label define

$$
G=\int\rho(y,t)\,dy\,dt,\qquad M=\int\rho(y,1/2)\,dy,
$$

$$
\mathcal E(\rho)=\int\left|
\frac{\rho(y,t)+\rho(y,1-t)}2-\rho(y,1/2)
\right|\,dy\,dt.
$$

Then $|G-M|\le\mathcal E$. Taking the absolute value before integrating
requires control of the magnitude at each label and phase.

**Proposition 1.** On a complete $C^2$ event strip,

$$
\mathcal E\le\int dy\int_0^1
\frac12\min(t,1-t)^2|\rho_{tt}(y,t)|\,dt.
$$

A uniform curvature upper $H$ on a label interval of length $L$
therefore gives $HL/24$. If the whole profile is convex,
$\mathcal E=G-M$.

*Proof.* Expand the two reflected values about the midpoint using the
integral second-derivative remainder, take absolute values, and integrate
the triangular remainder regions. The resulting Peano weight is
$\min(t,1-t)^2/2$, whose integral is $1/24$. Convexity makes the
reflected-minus-midpoint difference nonnegative. Completeness of the
strip and derivative domain is an assumption of this proposition.

**Proposition 2.** A nonnegative residual density satisfies
$\mathcal E(\rho_{\rm res})\le G_{\rm res}+M_{\rm res}$.

*Proof.* Bound the absolute difference by the sum of its three
nonnegative terms. Reflection preserves the phase integral. Positive
mass and each fixed-phase trace are preserved by an auxiliary coarea
chart with root multiplicities. They may therefore be enclosed in an
ordinary or fold chart without transporting the absolute functional.
Positive overlap is permitted for these upper charges.

Linearity of the reflected-minus-midpoint operator combines a complete
main certificate with the residual charge. Moving physical support
boundaries must retain their midpoint traces even for small
phase-integrated areas.

## 4. Complete interval construction

Arb balls enclose physical roots and elliptic kernels outward. Floating
solutions are proposals. Proof rectangles certify the physical branch,
label inversion, event enclosure, positive screen factor and negative
event derivative, and connect to the canonical physical strip. A failed
rectangle is subdivided or retains its upper charge.

A period-aware necessary slab encloses the full period range over its
label and width box. At its lower width endpoint, radial time divided
by the full period upper exceeds $n+1$. At its upper endpoint, radial
time divided by the full period lower is below $n-1$. Derivative
estimates exclude extra events in the required chart. Monotonicity of
$\Lambda/T$ is not inferred from that of $\Lambda$. Local contractions
are accepted only after a complete slab contains every root.

The benchmark main has 512 disjoint parent domains. Complete children
provide independent positive-density, curvature, phase-weighted Peano
and convex geometry-minus-midpoint bounds. A dynamic program selects
the smallest complete cover. Exact endpoints and rational Peano
breakpoints are replayed. The 103 main atlases retain recovered children
and exterior-width exclusions. Declaration rounding is contained in
those covers, but does not by itself complete the shell complements.

The ordinary extension uses an inner fold collar, ordinary radial
cover and outer fold collar. Only area and midpoint mass are charged
in auxiliary folds. The native ordinary reference defines the functional.
The narrower stage 23 inner collar reduces the conservative case 5
bound while retaining the original support. In cases 0 and 1 the
inner folds need a midpoint-specific exclusion, as does the outer
fold in case 1. For each sign, interval separation of $\Lambda/T$
from $n\mp q_-$ excludes width slabs, and negative $E_v$ bounds
the positive trace mass on each connected retained width block.
[Complete low-order proof](low_order.md)

## 5. Finite circular-cap budget

For an equatorial cap of angular radius 0.4, let $\beta(y,t)$ denote
the allowed azimuth half-width. On the certified positive source-speed
main, $B=\rho/|\Phi_t|$. The original variation bound consists of a
midpoint term $2\beta(y,1/2)B(y,1/2)$ and two signed positive-variation
terms weighted by $2\beta$. Its support and monotonicity hypotheses
are certified on the entire declared main. That formula is not directly
extended through source-azimuth stationary points.

Main variation and azimuth average share event variables. Polar cap
edges receive subslab integration, and every new child uses a fresh
root enclosure. The complete cap discrepancy adds the main variation
upper and a stationary-safe complementary charge. Its residual geometric
fee is included once.

We also integrate the actual cap indicator on a narrow complete
label strip using radial value enclosure and complex quadrature
of a combined kernel with independent monotone endpoint bounds.
Phase boxes wholly inside or outside the cap receive their strict
classifications. Boundary boxes retain their entire positive area
upper. Both signs and all phases are covered. This local method
uses the unwrapped azimuth directly and can beat the symmetric
variation bound's width floor on that strip.

## 6. Results and verification

The benchmark has $\kappa=10^{-3}$, $n=20$, $i=i_*$, main
$0\le Z\le24$, and the radii and band specified above.

| Quantity | Certified value |
|---|---:|
| Full-shell original functional | $2.4741641055\times10^{-10}$ sr upper |
| Upper / positive geometric lower | approximately 1.551351% |
| Both-sign complete convex prefix | $Z\le2.58837890625$ |
| Original main BV upper | $9.9410097743\times10^{-11}$ sr |
| Main azimuth average | $[5.4539858115,7.0120348053]\times10^{-10}$ sr |
| Complete complement discrepancy upper | $2.2659540016\times10^{-17}$ sr |
| Included residual geometric fee | $8.3750972744\times10^{-25}$ sr |
| Actual source fraction | $[2.771222\%,5.019672\%]$ |

On $159/64\le Z\le159/64+2^{-16}$ the direct source width is
below $2.588\times10^{-16}$ sr. The lower bound on the width of
the symmetric average-plus-BV interval there exceeds
$4.425\times10^{-16}$ sr. This strict local comparison is useful
evidence for direct phase integration. The full-shell finite
source interval remains wide.

A second direct trial covers $Z\in[0.125,0.12890625]$, a strip
256 times as wide. Both signs and all phases are covered by the
initial 900 leaves. Centering azimuth on the common implicit
event root encloses its variation across the transverse label.
On the remaining ambiguous leaves, two directional derivatives
and an $8\times8$ partition give a direct width below
$5.383\times10^{-14}$ sr, compared with the symmetric BV width
floor of $1.0246\times10^{-13}$ sr. Substitution on the disjoint
strip mildly tightens the full-shell enclosure above. Broader
deployment is needed to materially reduce its width.
[Continuation proof](transverse_phase.md) ·
[Direct strip certificate](results/transverse_tiles.json)

The nine complete examples are cases 0, 1, 3, 5, 6, 10, 12, 17 and
24. Case 6 at $60^\circ$ has the ordinary reference label
$\log(x/\epsilon)$, uses an inner fold below $2\kappa$ and an
outer inversion beyond 2.7, and retains the conservative
$2.9825376054\times10^{-6}$ sr whole-shell original-functional
upper. The order-seven cases at $75^\circ$ and $85^\circ$
use the same native label. Their complete complement midpoint
mass uppers are $1.9922291298\times10^{-5}$ sr and
$8.8610062022\times10^{-6}$ sr. The whole-shell original
functional uppers are $4.9494942315\times10^{-5}$ sr and
$3.6421552309\times10^{-5}$ sr, respectively. These are about 17.6
and 13.8 times the corresponding positive geometric lower
bounds. The certificates establish coverage at those two
inclinations. [Atlas and budget](results/complement_budget.json)

The narrow direct trial covers 685 disjoint sign/phase leaves,
with 12 point phase comparisons against the elliptic pole
representation. The original BV refinement has 128 complete
splits. The existing certificate chain retains the earlier
root, boundary, Peano and independent scalar and trajectory
checks. The finite verification entry points are listed in the
[reproduction guide](README.md).

## 7. Theory companion and completion criterion

The [theory companion](theory_draft.md) states independent effective
$\kappa^{1/6}$ bounds for geometry and for the actual fixed cap.
The polar occupation factor $p_{0.4}\simeq0.03919701704723$ is the
limiting source multiplier on its critical family. The effective
source threshold remains far below the finite benchmark, whose
source enclosure comes from the interval calculations above.

The finite methods paper requires a stable declared-domain,
tail and trace convention with reproducible representative finite
certificates. The nine full shells establish that scope. A claim of precise
finite-source ratios would require measurably improved direct
quadrature or a tighter finite benchmark enclosure. External
review remains deferred.

## References and reproduction

1. R.-Q. Pan and X. He, *A general method for solving light-like
   geodesics*, [arXiv:2306.04253](https://arxiv.org/abs/2306.04253).
2. S. E. Gralla and A. Lupsasca, *Lensing by Kerr Black Holes*,
   [arXiv:1910.12873](https://arxiv.org/abs/1910.12873).
3. M. D. Johnson et al., *Universal Interferometric Signatures of a
   Black Hole's Photon Ring*, [arXiv:1907.04329](https://arxiv.org/abs/1907.04329).
4. S. E. Gralla, A. Lupsasca and A. Strominger, *Observational Signature
   of High Spin at the Event Horizon Telescope*,
   [arXiv:1710.11112](https://arxiv.org/abs/1710.11112).
5. S. Hadar, D. Kapec, A. Lupsasca and A. Strominger, *Holography of the
   Photon Ring*, [arXiv:2205.05064](https://arxiv.org/abs/2205.05064).

The stage 26 README gives audit and full-build commands. Artifacts retain
exact ball encodings, source hashes, root/partition witnesses, scalar
diagnostics and runtime versions. The full-text comparison addresses
attribution of the inherited equations and lensing context. External
mathematical review remains pending.
