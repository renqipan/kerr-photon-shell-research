# Reproducible certification of single-order phase functionals near the Kerr photon shell

Working manuscript, stage23, 2026-11-17. Not submitted. External
mathematical review and final authorship/venue decisions remain pending.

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
positive geometric lower bound. Six finite shells are complete. All
103 declared main atlases are included; 97 shell complements remain open.
The error statements distinguish geometric accuracy from finite-source
precision and the numerical audit from external mathematical review.

## 1. Background and question

Kerr separation and elliptic null-geodesic solutions are established
background. Pan and He's construction [1] provides the parent research
setting. Analytic high-order lensing [2] and universal subring structure
[3] describe exponential image accumulation; the near-extremal screen
limit and critical inclination occur in [4]. These are not new claims
of the present work.

Our question is how to obtain a complete, reviewable finite certificate
for a single-order geometric calculation. A small quadrature residual on
sampled rays does not show that every phase is enclosed, that a visible
edge is charged, or that an isolated midpoint trace is small outside the
main region. An absolute phase functional adds another constraint: a
phase-dependent label change can alter it while preserving total area.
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
number used in [2]; the full polar period is $2T$.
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

Then $|G-M|\le\mathcal E$. Absolute value precedes integration;
signed midpoint cancellation is not an original-functional certificate.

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
boundaries must retain their midpoint traces; small phase-integrated
area does not justify discarding them.

## 4. Complete interval construction

Arb balls enclose physical roots and elliptic kernels outward. Floating
solutions are proposals. Proof rectangles certify the physical branch,
label inversion, event enclosure, positive screen factor and negative
event derivative, and connect to the canonical physical strip. A failed
rectangle is subdivided or retains its upper charge.

A period-aware necessary slab encloses the full period range over its
label and width box. At its lower width endpoint, radial time divided
by the full period upper exceeds $n+1$; at its upper endpoint, radial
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
in auxiliary folds; the native ordinary reference remains unchanged.
The narrower inner collar in this round reduces the conservative case 5
bound substantially without dropping any original support.

## 5. Finite circular-cap budget

For an equatorial cap of angular radius 0.4, let $\beta(y,t)$ denote
the allowed azimuth half-width. On the certified positive source-speed
main, $B=\rho/|\Phi_t|$. The original variation bound consists of a
midpoint term $2\beta(y,1/2)B(y,1/2)$ and two signed positive-variation
terms weighted by $2\beta$. Its support and monotonicity hypotheses
are certified on the entire declared main. That formula is not directly
extended through source-azimuth stationary points.

Main variation and azimuth average share event variables. Sensitive
label/phase edges are refined, and fresh children intersect the exact
scaled uniform parent bounds. The complete cap discrepancy is the main
variation upper plus a separate stationary-safe complementary charge.
Its residual geometric fee is already included and is not added twice.

## 6. Results and verification

The benchmark has $\kappa=10^{-3}$, $n=20$, $i=i_*$, main
$0\le Z\le24$, and the radii and band specified above.

| Quantity | Certified value |
|---|---:|
| Full-shell original functional | 2.474164105459e-10 sr |
| Upper / positive geometric lower | 1.551351e+0 percent |
| Both-sign complete convex prefix | $Z\le2.58837890625$ |
| Main cap BV | 9.964199851393e-11 sr |
| Complement cap discrepancy | 2.265954001595e-17 sr |
| Residual geometric fee | 8.375097274381e-25 sr |
| Main azimuth average | [5.332686965729e-10, 7.124666520921e-10] sr |
| Actual source fraction | [2.694061399915e-2, 5.092083415440e-2] |

Updated or new finite shells in this round are:

| Case | Order | Observer | Original full-shell upper (sr) |
|---:|---:|---|---:|
| 3 | 7 | critical | 8.285259167051e-5 |
| 5 | 12 | 50 degrees | 2.849589230011e-6 |
| 10 | 12 | critical | 1.308692523660e-6 |
| 12 | 20 | 50 degrees | 2.525252530346e-8 |

Including inherited cases 17 and 24, six shells are complete. The ordinary
and critical reference conventions differ; their absolute functional
values are not a coordinate-invariant comparison. The other 97 complements
remain open. Some low-order/ordinary bounds are conservative, and no
all-case small-error result is asserted.

There are 67,584 new C3 boxes and 132,640 exact Peano slabs. Every
new retained BV child, necessary-slab slope and new shell event root is
replayed. Costly C3 integral jets have 68 deterministic spot
re-integrations; the audit does not recompute every such integral.
Independent scalar checks use MP80 for finite and recentered mixed
derivatives and MP200 for tiny-spin support, clock and density tests.
Historical dependencies are read-only and hashed.

The true-source interval remains broad. The original geometric
functional's percentage is not a finite-source relative precision or
an observational flux error.

## 7. Analytic companion and ongoing questions

The companion proof establishes complete near-root support in a common
label core and charges all other branches with positive mass and trace
tails. It yields a uniform geometric coefficient and original-functional
relative remainder with exponent $1/6$, amplitude 2605571 and
$\kappa\le2.8687126243\times10^{-95}$, for $|\nu|\le1$ and
$1\le n\kappa^{1/3}\le6$. It proves no source-weighted leading
coefficient. Its threshold does not apply to the practical benchmark.
See the complete [companion proof](closure_proof.md).

Neither manuscript requires global convexity or small errors for all
103 cases as a common prerequisite. That is a statement of what the
claims need, not a rule that further research must stop. External review,
source-specific asymptotics, useful finite-parameter thresholds and
representative ordinary-case gaps remain scientifically relevant. Whether
to consolidate or expand a line of work should follow those findings
and the intended inference, as assessed in the completion plan.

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

The stage23 README gives audit and full-build commands. Artifacts retain
exact ball encodings, source hashes, root/partition witnesses, scalar
diagnostics and runtime versions. The full-text comparison addresses
attribution; it is not an exhaustive novelty clearance. External
mathematical review remains pending and no manuscript has been submitted.
