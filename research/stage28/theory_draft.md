# Effective fixed-cap and geometric limits near the critical inclination

Working manuscript, 27 November 2026

Fix mass units $M=1$, source radius 10, observer radius 30, the
physical shell $q_c\ge0$ and $0<w\le0.01$. Set
$b=\kappa^{1/3}$, $s=nb\in[1,6]$, $i=i_*+b^2\nu$ with $|\nu|\le1$.
Use the physical reference label $Z=\sqrt{\Theta_o}/b$ and
the exact finite radial legs. The following comparisons are
uniform over the stated family and the entire physical shell.

## Leading coefficient and observables

The leading model label satisfies $8X_0-4/X_0^2+C_i\nu=Z^2$.
The positive model width is the root of $J_0(X_0,\delta_s)=s$.
Set $a_0=P_*\delta_s/(-J_{0,v})$ and
$C(s,\nu)=2\int_0^\infty a_0\,dZ$. The positive lower
$C>2.407306654231\times10^{-11}$ is certified.
The observables are the complete geometric area $G$, the
isolated midpoint mass $M$ and the original symmetrized
absolute midpoint functional $\mathcal E$. They use positive
branch sums with zero extension off physical phase support.
For a static equatorial cap with angular radius $c=0.4$, the
actual area is $A_{\rm cap}$ and the limiting occupation
factor is $p_{0.4}\simeq0.03919701704723$ for any fixed azimuth.
[Support and coefficient](../stage23/closure_proof.md) ·
[Source coefficient calculation](../stage24/source_limit.md)

## Effective bounds

For $0<\kappa\le2.5767571091\times10^{-18}$,

$$
\max\left\{
\left|\frac{G}{\kappa^2C}-1\right|,
\left|\frac{M}{\kappa^2C}-1\right|,
\frac{\mathcal E}{\kappa^2C}
\right\}
\le84\kappa^{1/6}.
$$

Geometric area and isolated midpoint mass alone admit
$70\kappa^{1/6}$ for $0<\kappa\le5.8798524843\times10^{-18}$.
For the actual circular cap,

$$
\left|\frac{A_{\rm cap}}{\kappa^2p_{0.4}C}-1\right|
\le82\kappa^{1/6},\qquad
0<\kappa\le2.5767571091\times10^{-18}.
$$

The cutoffs in these statements correspond to the 10% target,
and the constants are selected from an explicitly recorded
finite window scan. The geometric and cap statements have
separate amplitudes. The finite-spin data at $\kappa=10^{-3}$
use the independent interval calculations in the methods
companion. [Effective cap rows](results/joint_window.json) ·
[Geometry rows](../stage27/results/relative_speed.json) ·
[Finite methods companion](finite_methods_draft.md)

## Proof dependencies and manuscript gate

1. Near-root graph existence, sign, physical width and complete
   support come from the phase-independent critical fold and the
   inherited entry and trial guards.
2. Shared positive radial slope moments control the finite-to-model
   clock and azimuth slope perturbations. The quartic high-degree
   term passes to the constant slope moment by integration by
   parts. Recentring the exact event state controls the remaining
   velocity conversion and the geometric density. The positive
   dimensionless moments give separate log-width and log-label
   derivatives of the common model azimuth-to-clock slope ratio.
3. For the static source, integrate the polar-edge error in phase
   and apply the periodic primitive with positive occupation
   weights. Bound the physical occupation using the certified speed
   ratio and the upper polar occupation. The fixed-radius radial endpoint charges and moving
   support charges are included through the corresponding slope
   errors and full geometric tail.
4. Absorb the core and tail terms on affine growing windows.
   Check every starting guard with Arb and extend them by the
   explicit monotonicity estimates. The theoretical statement
   concerns the declared critical family, and the code regenerates
   all selected constants.

The working manuscript has a uniform domain, an explicit exponent
and a replayable constant and proof chain. Its effective spin
range is still very small. The next quantitative target is
the recentered density comparison, which accounts for most
of the certified cap error at the reported effective cutoff.
[Joint ratio and occupation](joint_ratio.md) ·
[Shared local slopes](../stage27/shared_radial_slopes.md) ·
[Finite clock, recentering and polar edges](../stage26/phase_and_clock.md) ·
[Positive tail](../stage24/threshold_proof.md)
