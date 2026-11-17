# Stage 22: finite model differences, recentering and event comparison

This record uses $b=\kappa^{1/3}$, $x=b^2X$, $w=b^4\delta$,
$z=\kappa^2/x^2$, $h=x+z$ and $S=\rho+h$. The critical family is
$|\nu|\le1$, $i=i_*+b^2\nu$, $1\le nb\le6$, with source and observer
radii 10 and 30. Every numerical bound below is an interval enclosure.
It is essential to distinguish a fixed-window comparison of existing
roots from an integrated full-shell asymptotic theorem.

## Actual-event width bootstrap

The stage21 global necessary tube has $D_0=989157765$. For
$X\in[1/R,R^2]$ it first gives

$$
S\le b^2Q_0,\qquad Q_0=2R^2+4\sqrt{D_0}.
$$

Enter $S\le\sigma=2^{-20}$ with this coarse tube. The inherited stage6
cubic-root estimate gives $p\le3\rho$, $\tau=p+h\le3S$ and
$|A/A_{\rm cub}-1|\le600\tau$. Its smallness condition
$1024\tau\le1/4$ holds throughout this cube. Since
$A_{\rm cub}\ge4w$, $B>0$ and $C\ge4$,

$$
\Lambda\le2C_K(1-1800\sigma)^{-1/4}w^{-1/4},\qquad
C_K=\frac{\Gamma(1/4)^2}{4\sqrt\pi}.
$$

The polar period is enclosed directly on the coarse entry cube;
no small-relative-width derivative estimate is used to obtain it.
Combining $\Lambda\ge(n-1)T\ge T/(2b)$ with this upper bound proves
$w\le1395b^4$. The coarse entry guard remains mandatory. This is a
local-window bootstrap of actual events; it does not replace $D_0$
throughout the physical shell. At $R=64$, entry permits
$\kappa\le1.8987366771\times10^{-17}$ (printed lower).

The complete inverse tables for $R=64,128,256$ include the coarse
entry guard, the common radial/angular cubes and the negative event
denominator. At $R=64$, $-E_v\ge0.00082802293544/b$ (printed lower).
See [bootstrap](results/bootstrap_width.json) and
[inverse tables](results/inverse_constants.json).

## Mixed differences at the same scaled radius

The cubic leading model is

$$
\delta=\frac{p^2(p+H)}{p+X},\qquad H=X+X^{-2}.
$$

The regular coordinates $q=\rho/S$, $t=\rho/(\rho+x)$,
$e=w(\rho+x)/(\rho^2S)$ and $q_h=x/h$ avoid division by a vanishing
root. The existing normalized root vector fields generate every
mixed derivative through total degree three in $u=\log x$ and
$v=\log w$. We now differentiate those entire Taylor fields along
the physical-to-model state segment, rather than subtracting two
wide interval outputs. The inherited root comparison supplies
$|\Delta q|,|\Delta t|\le8S$, $|e-1|\le16S$, and relative base
coefficient errors $(512,256,1)S$.

For critical increments $Y=\Theta/b^2$, implicit reversion is also
differentiated along the state segment. At its leading endpoint,
the potential derivatives are those of $g(X)=8X-4/X^2$, while
$q_h$ and $\mu=b^2/h$ are held fixed. The 144 compact cubes cover
the entire interpolation. All denominators are positive on their
over-enclosures. For each coefficient and $p+q\le3$ the output gives

$$
\frac{|\partial_u^p\partial_v^q(C_\kappa-C_0)|}{C_0}
\le K_{pq}^{\rm ord}S,\qquad
\frac{|\partial_Y^p\partial_v^q(C_\kappa-C_0)|}{C_0}
\le K_{pq}^{Y}\Delta,
$$

where $\Delta=\max(S,w/h,|i-i_*|)$ and $C_0$ in a denominator
means the model coefficient at the base point. These are comparisons
at the **same scaled $X,\delta$**. They do not yet compare all mixed
C3 derivatives after shifting the base to $X_0(Z,\nu)$.
See [mixed differences](results/model_difference.json).

## Infinite kernels, the sextic and finite endpoints

Positive coefficient weights transfer coefficient differences to
the normalized radial kernel. A dual Taylor enclosure of the inverse
square root gives the mixed coefficient-difference contribution.
There is an additional sextic term in the exact turning-point kernel,
which must not be absorbed into a relative small-coefficient claim.
Interpolate

$$
Q_t=A+By^2+Cy^4+ty^6,\qquad 0\le t\le1.
$$

Mixed derivatives of $Q_t^{-3/2}$ are bounded by $H_{pq}Q_t^{-3/2}$,
using the positive normalized coefficient jets. Integrating the
$t$ derivative reduces the difference to the undifferentiated kernel
gap. Since $Q_0\ge4y^4$, this gap is at most
$\min(1/16,1/(2y^2))$. Its four-leg integral, split at $y=1$, is
at most $9/4$. The differentiated two finite endpoint tails are
included separately with the stage21 mixed endpoint integral bounds.
Consequently

$$
|\partial_Y^p\partial_v^q(\Lambda_\kappa-\Lambda_0)|
\le M_{pq}\Delta\Lambda_0+\frac94H_{pq}+F_{pq}.
$$

The ordinary version uses $S$ in place of $\Delta$. After multiplication
by $b$, the additive term is $O(b)$, including finite-distance effects.
This is a genuine mixed finite-time comparison at matched $X$;
it is not yet the full recentered mixed C3 event comparison.
See [time difference constants](results/time_difference.json).

## Critical value recentering

Write $\epsilon=b^2$. Collecting the exact potential before interval
evaluation gives

$$
\left|\frac{\Theta_\kappa}{b^2}
-\left(8X-\frac4{X^2}+C_i\nu\right)\right|
\le C_\Theta b^2,\qquad C_i=\Theta_*'(i_*).
$$

The certificate includes the inclination Taylor remainder and all
width terms. It partitions $X$ geometrically to keep reciprocal
dependencies finite. Since $g_{\log X}=8(X+X^{-2})\ge8$, the unique
model label satisfies

$$
|\log(X_\kappa/X_0(Z,\nu))|\le C_\Theta b^2/8.
$$

The domain guard keeps $X_0\in[1/(2R),2R^2]$. This is a pointwise
label comparison; no invariance of an absolute functional under a
phase-dependent relabeling is invoked.
See [value recentering](results/recentering.json).

## Existing event roots and density: a complete local comparison

The model clock denominator is distinct from the source-azimuth phase
denominator. The stage18 positive moment estimate gives

$$
-J_{0,v}\ge\frac{4}{T_0\,124^{3/2}\sqrt{H+p}}.
$$

On the enlarged model window and $J_0\in[1/2,12]$, $p\le U$, so
we use $m_J=4/[2RT_0\,124^{3/2}\sqrt{2+U}]$. The source-phase
ratio bound $c_\Phi/R^3$ is **not** substituted for this clock slope.

For an existing physical event, $|b\Lambda/T-nb|\le b$.
The zeroth finite-time and period comparisons first place the
matched model time in $[1/2,12]$. The label shift changes it by at
most $12(e^{M_u C_\Theta b^2/8}-1)$. Monotonicity and $m_J>0$
then compare the model root at $s=nb$ to the physical root:

$$
|\log(\delta_\kappa/\delta_0(Z,\nu,s))|
\le L_1b+L_2b^2.
$$

The width derivative of the finite-time comparison, the period
derivative, the bounded source initial-phase derivative and the
leading mixed $uv,vv$ time derivatives give

$$
|-bE_v-(-J_{0,v})|\le S_1b+S_2b^2.
$$

The table retains every smallness guard, including coarse entry,
relative period and radial errors, model-time levels, label shift,
relative clock slope and screen error. The resulting physical density
at an existing root obeys

$$
\left|\frac{\rho_\kappa(Z,t)}{b^6\rho_0(Z,s,\nu)}-1\right|
\le K_1b+K_2b^2.
$$

Indeed the ratio is the product of the screen ratio, width ratio and
inverse clock-slope ratio. When their errors are at most $1/4$, its
error is bounded by four times their sum. At $R=64$, outward values
are $K_1\le6.440201\times10^{13}$ and
$K_2\le1.174306\times10^{22}$, with the printed lower threshold
$\kappa\le4.6796350626\times10^{-43}$.
These conservative local amplitudes are not claimed as practical-spin
precision. Four independent MP80 cases are inside the published
threshold and check roots, full finite clocks and exact screen densities.
See [event comparison](results/event_comparison.json) and
[independent diagnostics](results/event_comparison_validation.json).

## What is still needed for the requested full-shell result

The table does not prove a complete correspondence of physical and
model roots for every phase throughout a shared integration support.
It also is not a polynomial majorant valid for every growing $R$:
it gives three explicit fixed windows. Uniform integration requires
that support/root-count correspondence, any boundary trace charges,
a growing-window majorant of the combined constants, and the model
coefficient tail in the same reference convention. The existing
finite-shell tail and positive $C(s,\nu)$ lower bound do not supply
these missing steps by themselves. Recentered mixed C3 differences
remain a separate derivative obligation. Therefore an integrated
finite-parameter leading-coefficient expansion and a complete-shell
relative power theorem remain unproved here. The full-shell
$\kappa^{1/6}$ objective remains conditional.
