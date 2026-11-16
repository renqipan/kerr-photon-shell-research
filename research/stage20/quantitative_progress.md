# Stage 20 quantitative theory: critical C3 transmission and a fixed far tail

All bounds below state their parameter domains separately. The finite
benchmark at $\kappa=10^{-3}$ is not inside the small-spin far-tail domain.
These ingredients do not yet constitute a uniform full-shell relative
remainder theorem. Exact constants appear in the linked certificates;
the inequalities printed here use conservative outward decimals.

## A sharper positive critical leading coefficient

Let $b=\kappa^{1/3}$, $s=nb$, $i=i_*+b^2\nu$, and
$H=X+X^{-2}$. The leading model width and its positive quartic are

$$
\delta=\frac{p^2(p+H)}{p+X},\quad
A_0=8p^2+4(H+X)p+\frac{4(H-X)Xp}{p+X},\quad B_0=12p+4H.
$$

The exact model time is

$$
J_0(X,p)=\frac8{T_0}R_F(0,B_0+4\sqrt{A_0},8\sqrt{A_0}).
$$

This identity also follows from positive quartic quadrature. Divide
$1.8\le X\le4$ into 64 closed tiles. On each entire tile choose a point
$p_->0$ and prove $\inf J_0(X,p_-)>6$. Since model time decreases with
$p$, every root $J_0=s\le6$ has $p_s>p_-$ and hence a positive uniform
width lower bound. Bisection is only a proposal method; the strict final
interval comparison is the certificate.

Write $g(X)=8X-4/X^2$ and $C_i=\Theta_*'(i_*)>0$. Every tile is visible
for all $|\nu|\le1$. Its image in $Z=\sqrt{g(X)+C_i\nu}$ has length at least

$$
\frac{g(X_b)-g(X_a)}{\sqrt{g(X_b)+C_i}+\sqrt{g(X_a)+C_i}}.
$$

These images are disjoint apart from endpoints for every fixed observer.
Using the inherited model inequality $0<-J_{0,v}\le J_0=s\le6$ yields

$$
C(s,\nu)=2P_*\int\frac{\delta_s}{-J_{0,v}}\,dZ
\ge2.4073066542\times10^{-11},\qquad1\le s\le6,\quad|\nu|\le1.
$$

The [coefficient certificate](results/leading_lower.json) improves the
stage-19 lower bound by approximately $8.42\times10^{16}$. It bounds the
limiting model coefficient, not its finite-spin expansion error. Five
independent MP80 quartic integrals check the RF normalization.
For completeness, $1\le\partial_{\log p}\log\delta\le2$, while each
positive summand of $A_0$ has log-$p$ elasticity at most two and $B_0$
has elasticity at most one. Thus $0<Q_v\le2Q$ for the positive model
quartic $Q=A_0+B_0u^2+4u^4$. Differentiating its positive integral gives
$0<-J_{0,v}\le J_0$, independently of the RF implementation.

## Critical period and cancelled-screen derivatives

The stage-19 critical cube gives $|u^{(j)}|\le U_j\eta$ for
$u=\log x$, $v=\log w$, $\eta=w/h$, $h=x+\kappa^2/x^2$, $j=1,2,3$.
Freeze the base state and interpolate the three jets by
$u^{(j)}=\tau\lambda_j$, $|\lambda_j|\le U_j$, $0\le\tau\le\eta$.
The exact width and label identities propagate these jets through
$x$, $z=\kappa^2/x^2$, $\eta$ and $x/h$. At $\tau=0$, every positive-order
$v$ derivative of the period and screen factor vanishes. Interval bounds
on the auxiliary $\tau$ derivative therefore give a factor of $\eta$.

On the stage-19 cube, additionally $0\le\Theta\le0.1$, with $\Theta$
fixed in $v$, the [prefactor certificate](results/prefactor_c3.json) gives:

| $j$ | $|T^{(j)}|/(T_0\eta)$ | $|(P_{\rm fold}/b)^{(j)}|/(P_*\eta)$ |
|---:|---:|---:|
| 1 | $\le0.001317171$ | $\le0.016212955$ |
| 2 | $\le0.001322513$ | $\le0.016358853$ |
| 3 | $\le0.001333229$ | $\le0.016652147$ |

The screen denominator is cancelled analytically before the blow-up cube
closure is evaluated. The period uses 64 angular integral slabs and 16
ratio slabs. Six independent MP80 implicit critical-label computations
check all three derivative orders. These are pure log-width derivatives;
they do not close all mixed radial/event derivatives.

## Transmitting the drift to the radial C3 coefficients

This additional step was completed after the interrupted finite audit.
Let $\rho$ be the positive radial root and set

$$
S=\rho+h,\quad q=\rho/S,\quad t=\rho/(\rho+x),\quad
q_h=x/h,\quad e=\frac{w(\rho+x)}{\rho^2S}.
$$

The exact radial coefficients are $A=4r\rho S a$, $B=4rS\beta$,
$C=4(r+\rho)$, where $r=1+x$ and the normalized $a,\beta,R$ are the
regular functions from [stage18](../stage18/normalized_jets.py).
$R=\partial_v\log\rho$ at fixed $x$.
Implicit differentiation at fixed $w$ gives a regular function
$D=\partial_u\log\rho$. In particular, the normalized label derivative
of the inverse-root residual is

$$
D=-\frac{L_u-eK_u+t^2Se^2J_u/(4r)}{a},\qquad
L_u=\frac{x}{r}+(1-q)(3q_h-2),
$$

$$
K_u=\frac{3(x+2)\rho^2(1-t)}{8r^{3/2}}
+\frac{x(5x+8)t}{4\sqrt r}
+(1-t)\left[\sqrt r(1+z)+\frac{3x(1-z)}{2\sqrt r}\right],
\qquad J_u=\frac{3x^3-14x^2}{4}-2x\rho.
$$

The subscripts in these three displayed normalized expressions denote
the collected derivatives after cancelling their common factors.
No division by $x$, $\rho$ or $S$ remains.
Along the drifting critical chart, put $R_c=R+D u_v$. The exact ODE is

$$
x_v=xu_v,\quad z_v=-2zu_v,\quad\rho_v=\rho R_c,
$$

$$
q_v=q(1-q)[R_c-(3q_h-2)u_v],\quad
t_v=t(1-t)(R_c-u_v),\quad(q_h)_v=3q_h(1-q_h)u_v,
$$

$$
\frac{e_v}{e}=1-(2+q-t)R_c+
[(1-t)-(1-q)(3q_h-2)]u_v.
$$

Formal interval jets solve this ODE through order three. Differentiate
with respect to the auxiliary $\tau$ used above, with initial state fixed.
At $\tau=0$ the result is the exact frozen-$x$ jet. Thus for $f=A,B,C$,

$$
\left|\frac{f_{\rm critical}^{(j)}-f_{\rm frozen}^{(j)}}{f(0)}\right|
\le K_{f,j}\eta.
$$

On $S\le2^{-20}$, $\eta\le2^{-10}$, $|e-1|\le16S$, and the inherited
critical-drift hypotheses, the [144-cube certificate](results/critical_radial.json)
gives the following conservative upper bounds:

| coefficient | $K_{f,1}$ | $K_{f,2}$ | $K_{f,3}$ |
|---|---:|---:|---:|
| $A$ | 4.385548 | 27.392189 | 173.131822 |
| $B$ | 1.501249 | 5.770279 | 25.989706 |
| $C$ | 0.000001296840 | 0.000005946330 | 0.000032518985 |

Combining this with the stage-18 model comparison gives
$L_{f,j}S+M_{f,j}\eta$, with
$M_{f,j}=(1+c_f2^{-20})K_{f,j}$ and $c_A=512$, $c_B=256$, $c_C=1$.
This composition retains all stage-18 comparison hypotheses. It closes
the pure critical log-width coefficient transmission. Mixed label
derivatives, the integrated time comparison and event-inverse errors
still require separate bounds. Six independent MP80 moving-root
computations check both the exact jets and their difference from frozen
jets.

## A common growing-window domain for these components

For $R,D\ge1$, restrict simultaneously to the physical near branch with
$1/R\le X=x/b^2\le R^2$, $0\le Z\le R$, $w\le Db^4$ and $|\nu|\le1$.
The inherited physical root comparison gives $\rho<4p\le4\sqrt w$.
Also $h/b^2=X+X^{-2}\ge1$. Hence

$$
S\le b^2(2R^2+4\sqrt D),\qquad\eta\le Db^2.
$$

A sufficient common domain for all the pure-$v$ certificates above is

$$
b^2\le\min\left\{\frac{2^{-20}}{2R^2+4\sqrt D},
\frac{2^{-10}}{D}\right\}.
$$

It enforces $S\le2^{-20}$, $\eta\le2^{-10}$, $w\le2^{-30}$,
$x,z\le2^{-20}$, $\Theta=b^2Z^2<0.1$ and $|i-i_*|\le2^{-20}$.
It also ensures $x>\kappa$, $x<1$ and $\eta_c>0$ on this near branch.
The stage-6 root-comparison small-spin/width conditions are consequently
satisfied. Retaining the stage-18 comparison hypotheses, the critical
radial model error is bounded by

$$
b^2\big[L_{f,j}(2R^2+4\sqrt D)+M_{f,j}D\big].
$$

Period and normalized-screen pure-$v$ errors have the corresponding
$b^2D T_j$ and $b^2D P_j$ bounds. Their constants thus have explicit
polynomial growth in $R$ and $\sqrt D$, rather than unspecified window
dependence. [The window ledger](results/growing_window.json) supplies six
explicit examples with component thresholds. This is not a complete
window remainder: mixed derivatives, integrated time and event-inverse
errors are not included. Nor is a necessary event-width bound inferred
from a model root bound; $w\le Db^4$ is an explicit window restriction.

## A uniform fixed physical outer tail

The [far certificate](results/uniform_far.json) covers the continuous
family $0<\kappa\le10^{-9}$, $|i-i_*|\le10^{-6}$, $n\ge64$, restricted
to the visible physical shell with $x\ge0.1$. The arithmetic closure
includes $\kappa=0$; the stated physical theorem uses positive spin.
This fixed region is only one part of a growing-window tail.

Eighty $x$ tiles prove positive normalized inverse-root coefficients and
fixed-$x$ time monotonicity throughout $0\le w\le0.01$. For suitable
certified $a_0,b_0>0$, $A\ge a_0\sqrt w$, $B\ge b_0$ and $C\ge4$.
Split the positive radial integral at transformed radius one, bounding
the lower part by its quadratic and the upper part by $u^6$. Both radial
legs then satisfy

$$
\Lambda\le\frac4{\sqrt{b_0}}
\operatorname{asinh}\sqrt{\frac{b_0}{a_0\sqrt w}}+2
\le L\log(1/w)+C_0.
$$

Full-band period bounds and $N\ge n-1$ at every event imply
$w\le W_n=\exp(\ell_0-cn)$, with $c\ge0.3060173596037$.
The coefficient proof never differentiates this necessary width inequality.
The proposed root enclosure $\rho\le4\sqrt{W_{64}}$ is itself certified
by a positive inverse-root derivative and a strict endpoint width test
on every tile; it is not assumed from a numerical root.

The regular root ratio $\rho_x/\rho$ bounds the fixed-$w$ coefficient
derivatives, and hence $|N_x|\le C_N(n+1)$ at any event. The estimate uses
$N\le n+1$ only after differentiating the integrand. A positive quadratic
moment gives a lower bound on $-\Lambda_v$ including the zero-width
closure. Period drift, initial phase and fold-label drift contribute
at most $C_E(n+1)W_n$. This function decreases for $n\ge64$, and its
threshold value is smaller than half the radial slope lower bound.
Thus every physical event root has $-E_v\ge0.0518625527$ in the relevant
chart. A continuous one-variable event function cannot have two roots
if every root is a strictly negative crossing. No monotonicity of
$N$ or inverse source-azimuth speed is asserted.

The ordinary $x$ chart covers $0.1\le x\le2.31$ with positive observer
potential. The unscaled outer fold $U=\sqrt\Theta$ covers the visible
edge on $2.2\le x\le2.7$. The negative $\Theta_x$ sign, endpoint signs
and complete screen Jacobian are certified on 24 tiles. Overlap is
allowed because these are positive upper estimates. The outer initial
phase uses its complementary elliptic representation and the physical
$u_+\le1$ identity, avoiding the observer-edge square-root derivative.

Geometry and the isolated midpoint trace are bounded separately:

$$
G_{\rm far}\le0.064950437W_n,\qquad
M_{\rm far}\le1.252357102W_n.
$$

For the common-fold sheet density, coarea preserves total mass and each
fixed-phase trace, even across a turning point. Zero extension and the
triangle inequality give $\mathcal E_{\rm far}\le G_{\rm far}+M_{\rm far}$.
This justifies the same original functional at the fold support boundary
without dividing by the source-azimuth velocity. In particular,

$$
\mathcal E_{\rm far}\le227e^{-0.306n}\ \mathrm{sr}.
$$

Four independent MP80 positive radial quadratures and differentiated
integrands check both charts, including $U=0$.

## Absorbing this tail into a relative power

For $1\le nb\le6$, $|\nu|\le1$, $0<b\le10^{-3}$, the model lower bound
above and the fixed far estimate imply

$$
\frac{\mathcal E_{\rm far}}{\kappa^2C(s,\nu)}
\le\frac{227}{2.4\times10^{-11}}b^{-6}e^{-0.306/b}
\le4\times10^{-101}\kappa^{1/6}.
$$

After division by $b^{1/2}$, the right side increases with $b$ because
$0.306-6.5b>0$. Evaluate at $b=10^{-3}$, use $\sqrt{10}<3.163$ and
$e^{-306}<1.3\times10^{-133}$. The latter follows from the exact integer
comparison of the positive Taylor sum

$$
\sum_{j=0}^{1000}\frac{306^j}{j!}>\frac{10^{134}}{13}.
$$

The [power absorption certificate](results/far_power.json) replays this
integer inequality and all input comparisons. This supplies an explicit
power, amplitude and spin threshold **for this tail component only**.
The inner/intermediate growing-window tail, full coefficient expansion,
mixed derivatives and complete event inversion remain open. The full-shell
relative $\kappa^{1/6}$ target remains conditional.
