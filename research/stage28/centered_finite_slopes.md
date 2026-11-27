# Centered finite radial derivatives and wider cap strips

Write $E=\Lambda/T+q_\sigma$ for the event clock on the fold
and $\Phi=Phi_r+\Phi_\theta$ for the complete source azimuth.
A directional derivative $D=\partial_Z+\beta_*\partial_v$
uses a fixed scalar proposal $\beta_*$ for the local width slope.
The reference $\omega_*=175$ is fixed for these benchmark strips.
In each direction, define $C_D=(\Phi|_t-\omega_*E)_D$ with
the source endpoint phase $t$ held fixed. The exact event-root
derivatives then satisfy

$$
\left.\Phi_Z\right|_{\mathrm{event}}
=C_D-\frac{C_v}{E_v}E_D,\qquad
\Phi_t=\omega_*+\frac{C_v}{E_v}
+\left.\partial_t\Phi_\theta\right|_{\mathrm{orbit}}.
$$

These are identities for arbitrary choices of the two proposals.
The exact fold relation gives
$x_D=(2\epsilon Z-\Theta_v\beta_*)/\Theta_x$.
For $\partial_v$ use $x_v=-\Theta_v/\Theta_x$.
The event equation fixes the zeroth-order time $\Lambda$
when differentiating $\Lambda/T$ at an event root. The explicit
polar speed follows from differentiation of the inverse polar
amplitude, giving $2K\ell/[\sqrt W(1-u_+\sin^2\alpha)]$.

In the radial derivative, combine the clock and azimuth
weight as $H_r-\omega_*/T$ **before** differentiating their
integrands at fixed radial variable. The reciprocal period
in this contrast is held at its local zeroth value. Its
derivative and the initial polar-phase derivative are added
as the exact angular clock correction. On each finite leg,
differentiate the regularized integral at fixed $u$.
Integrate to a fixed lower endpoint of the interval for
$V_j=\sqrt{R_j-1-x-\rho}$. Bound the short remainder by a
positive length interval times the derivative integrand.
Add the exact moving-boundary term $f(V_j)D V_j$.
The complex quadrature checks the regular branch of the square
root and rejects nonfinite enclosures.

On six benchmark phase cells, the new transverse slope
width is below 38% of the earlier independent derivative
procedure. The phase slope width is also below one half of
the comparison width. Both intervals overlap the earlier
enclosure. [Point diagnostics](results/checks.json)

The four disjoint new strips begin at the right endpoints of the
stage 27 direct subdomains and have width $1/32$ each.
Use four label slices per strip. Within every active parent
phase cell, use two exact azimuth anchors at the respective
label-half midpoints and the phase midpoint. On each half,
an adaptive dyadic partition evaluates the mean-value
enclosure from both certified derivatives. A strict
cap dot-product comparison gives a positive lower or zero
upper mass as applicable. Ambiguous leaves retain their full
upper charge at the $64\times64$ lattice resolution.
The prior quarter-phase exclusion applies to the complete
reference main in the original label $Z$. [Quarter-phase certificate](../stage11/results/bv_window_017.json)

The full main uses the new disjoint direct strips, the
prior accepted strips, and the restricted original BV
and azimuth-average bounds on the rest of the main.
The complete shell complement charges are included once.
[Strip comparison and recombination](results/source.json)

| New $Z$ interval | Restricted BV plus average width (sr) | Direct width (sr) |
|---|---:|---:|
| $[2.015625,2.046875]$ | $2.114\times10^{-12}$ | $1.017\times10^{-12}$ |
| $[2.265625,2.296875]$ | $2.085\times10^{-12}$ | $1.180\times10^{-12}$ |
| $[2.515625,2.546875]$ | $2.107\times10^{-12}$ | $1.135\times10^{-12}$ |
| $[2.765625,2.796875]$ | $2.097\times10^{-12}$ | $1.119\times10^{-12}$ |

The widths are rounded for reading. The new label width is
$1/8$, twice the width added in stage 27. The new computation
uses 6464 certified anchors in total, while the stage 27
comparison used 8043 additional anchors after its initial
phase grid. Every new strip improves the evaluated
BV-plus-average interval. The full data also record the
comparison with the lower bound on the symmetric BV width.
The numerical gain is measured using the evaluated interval.
