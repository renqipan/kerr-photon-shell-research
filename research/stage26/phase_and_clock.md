# Weighted azimuth moments and the first clock remainder

This note retains the stage 25 shell, radii, cap and critical family.
The uniform comparisons apply for $|\nu|\le1$ and
$1\le n\kappa^{1/3}\le6$, with $b=\kappa^{1/3}$. They use the
full-band completeness and tail arguments of stages 23–25.
External mathematical review remains deferred.

## A positive moment adapted to the source phase

Use $v=\log\delta$ and the positive model turning root $p$. Set
$H=X+X^{-2}$, $S_m=p+H$, $q=p/S_m$, $t_0=p/(p+X)$,
$a_m=2+q-t_0$, $\beta_m=1+2q$ and
$\alpha_m=2\beta_m/a_m-t_0$. With the quartic
$Q_0=A+B u^2+4u^4$, the normalizations are
$A=4pS_m a_m$, $B=4S_m\beta_m$, $A_v=4pS_m\alpha_m$.
The azimuth kernel is $H_0(u)=2/(X+p+u^2)$, and
$\Psi=4\int_0^\infty H_0 Q_0^{-1/2}\,du$.
Both $-H_{0,v}$ and $(Q_0)_v$ are nonnegative.

Keeping the contribution of $A_v$ and substituting
$\lambda=u\sqrt{B/A}$ gives

$$
-\Psi_v\ge \frac{H_0(0)}{\sqrt{S_m}}
\frac{\alpha_m}{a_m\sqrt{\beta_m}}
\int_0^8\frac{d\lambda}
{(1+h_m\lambda^2)(1+\lambda^2+d_m\lambda^4)^{3/2}},
\quad
h_m=\frac{a_m t_0}{\beta_m},\quad d_m=\frac{a_mq}{\beta_m^2}.
$$

The positive measure $(1+\lambda^2)^{-3/2}d\lambda$ has
primitive $\lambda/\sqrt{1+\lambda^2}$. Its multiplier decreases
in $\lambda,h_m,d_m$ on this domain. Use right endpoints for
the multiplier and exact measure differences on 128 intervals.
A cover of 528 boxes encloses the full triangle
$0\le q\le t_0\le1$. This proves a uniform positive prefactor
$M_\Phi>0.3242333550006$. The interval calculation is in
[the phase certificate](results/weighted_phase.json).

At the exact event and recentered model, $X+p\le2R^2$,
$S_m\le5R^2$, $J_0\le12$ and $T_0<2$. Therefore

$$
\frac{\Psi}{-\Psi_v}\le\frac{24\sqrt5 R}{M_\Phi},
\qquad
-\Psi_v\ge\frac{M_\Phi}{2\sqrt5 R^3}.
$$

The second display keeps a factor two in reserve. The first is the
important estimate for the perturbation. It compares the actual
weighted phase and its derivative before replacing the derivative
by a global lower.

## Radial and angular perturbations

The physical kernel $H_b$ is the combined two-horizon expression
from [stage 25](../stage25/source_proof.md), with $U=X+P+u^2$,
$U_0=X+p+u^2$ and $e=b^2R^2\le2^{-20}$. Its orbital numerator has
$L=-X^2+2/X+\delta\sqrt{1+x}(1-x/2)$. On the window $X\ge1/R$ and
$R\ge32$, division by $U\ge X$ yields

$$
|L|/U\le50R^2,\qquad |L_v|/U\le50R^2.
$$

For the value use $X+2/X^2+1395/X\le(3+1395/32)R^2$
and $\sqrt{1+x}(1-x/2)\le1$. For the derivative use
$|(\log X)_v|\le1000b^2$, $\delta_v=\delta$ and the derivative
$-3x/(4\sqrt{1+x})$ of the last factor. The stage 25 root ratios give
$|U/U_0-1|\le192e$, $|U_v-p_v|/U_0\le640e$ and $|U_v|/U\le3$.
For the second bound, the fixed-label comparison costs $208Sp$,
where the physical $S\le3e$, and the two drift terms cost at most
$8000b^2P+1000b^2X$. Substituting $P/p\le1+192e$ and $R\ge32$
makes their combined bound less than $640eU_0$.

The extra factor in $H_b/(2/U)$ is

$$
K_b=a_{\rm Kerr}
\frac{1-(b^2 L+b^4)/(2U)}{1-b^2/U^2}.
$$

The numerator differs from one by at most $26e$ and its derivative
is bounded by $102e$. The denominator is at least $1-e$ and its
derivative is at most $6e$ in magnitude. Thus $|K_b-1|\le28e$ and
$|(K_b)_v|\le110e$. The ratio $U_0/U$ differs from one by at most
$193e$, and $|U_v/U-p_v/U_0|\le835e$. Multiplication gives the
conservative envelope

$$
|H_b-H_0|\le300eH_0,\qquad
|(H_b)_v-(H_0)_v|\le2000eH_0.
$$

Also $|H_b|, |(H_b)_v|\le2H_0$. The coefficient interpolation from
stage 22 gives quartic inverse-root differences of at most
$3\cdot257 e Q_0^{-1/2}$ and $3\cdot1055 e Q_0^{-1/2}$
through first width order. Multiplying these differences and using
$|\partial_v Q_0^{-1/2}|\le Q_0^{-1/2}$ gives a pointwise first
derivative product error at most $10200e H_0 Q_0^{-1/2}$.
The undifferentiated error has a smaller constant.

The sextic gap is at most $b^2/16$, since the physical quartic
dominates $4u^4$. Here its derivative is at most three times the
gap, because the available coefficient estimate is
$|(Q_b^{(4)})_v|\le2Q_b^{(4)}$. Including $H_b$ and its derivative,
the two-leg contribution is at most
$2 b^2\int_0^\infty H_0\,du=2\pi b^2/\sqrt{X+p}$.
With the two model tails and the moving endpoints, use the
stage 25 bound $16b^3$. Dividing those terms by the weighted
phase moment costs less than $100R^3b^2/M_\Phi$.

The source latitude endpoint in the angular phase has explicit
$t$ derivative at most 20. Indeed $|\ell/\sqrt W|<2$, the
third-kind amplitude integrand is at most $1/0.4$ and the
polar amplitude derivative at fixed state is bounded by
$\pi\sqrt{1.2}$. The remaining width terms retain the stage 25
bound $10^9e(n+1)$. At the exact event $nb\le6$ and $|b E_v|\le15$.
The normalized angular phase derivative is then at most $8000b^2$.
Thus the relative same-point full phase derivative error is at most

$$
\frac{|b^3\Phi_v-\Psi_v(X,\delta)|}{-\Psi_v(X,\delta)}
\le K_\Phi R^3b^2,\quad
K_\Phi=\frac{10200\cdot24\sqrt5+16000\sqrt5+100}{M_\Phi}.
$$

This comparison includes the complete radial phase derivative
and the angular part. The code uses the upper endpoint for
$K_\Phi$ and checks the inherited interpolation constants.

## Recentring and source assembly

Write $\xi=\log X$ and $U_0=X+p+u^2$. The model radial slope
integrand is a positive sum proportional to the terms
$p_v U_0^{-2} Q_0^{-1/2}$ and
$(Q_0)_v U_0^{-1} Q_0^{-3/2}$. The stage 25 positive-sum
bounds give $\partial_v\log p_v\ge3/8$,
$\partial_v\log (Q_0)_v\ge-13/8$,
$0\le\partial_v\log U_0\le1$ and
$0\le\partial_v\log Q_0\le2$. The upper width derivatives of
$\log p_v$ and $\log (Q_0)_v$ are $5/4$ and $9/4$.
Thus the first term's width log derivative lies in
$[-21/8,5/4]$ and the second's in $[-45/8,9/4]$.
For the $\xi$ derivative the second term gives the larger bound,
$45/4+3+9=93/4$. The integral therefore satisfies

$$
|\partial_v\log(-\Psi_v)|\le45/8,\qquad
|\partial_\xi\log(-\Psi_v)|\le93/4.
$$

For width displacement $d_v$ and label displacement $d_\xi$,
set $h=(45/8)d_v+(93/4)d_\xi$. The slope ratio along this
recentring is in $[e^{-h},e^h]$. The recentered relative phase
error $\eta_\Phi$ is at most $e^h K_\Phi R^3b^2+(e^h-1)$.
With $\eta_E$ the relative clock error, the exact event denominator
gives $\eta\le(\eta_\Phi+\eta_E)/(1-\eta_E)$ for the relative
speed error. The assembly below uses a bound on cap occupation
and the positive frozen frequency.

## Use the local derivative of the fold to recenter the root

For the finite radius $x=b^2X$ put $z=b^2/X^2$ and
$H=X+X^{-2}$. On the inherited support domain, $H\ge1$,
$X^2\le R^2H$ and $1/X\le H$. In the finite Carter constant
the unnormalized critical numerator differs from $3+8x-4z$
by $6x^2-x^4-4xz(3+3x+x^2)$. Its absolute error is at most
$7x^2+13xz$. The spin normalization adds at most
$4b^6/(1-b^6)$ before the width correction. The latter costs at
most $8wx$ since $q_c<4$. Together these terms give an error
below $8R^2H b^4$.

The angular momentum obeys

$$
|\ell-2|\le
\frac{b^4}{a_{\rm Kerr}}\left(X^2+\frac2X+1395+3b^2\right)
<2.4R^2H b^4.
$$

The cube check gives $|\ell|<3$, $\cot^2 i<1$ and an absolute
second derivative below 100 for $3+\cos^2 i-4\cot^2 i$.
The Taylor and spin terms cost at most $51b^4$. Hence

$$
\left|\frac{\Theta}{b^2}-g(X)-C_i\nu\right|
\le24R^2H b^2,\qquad g(X)=8X-4/X^2.
$$

The support proof already places $X_0/X$ in $[1/2,2]$. At every
intermediate label $g_\xi=8(X+X^{-2})$ is at least $2H$ with
$H$ evaluated at the physical endpoint. Thus $d_\xi\le12R^2b^2$.

Since $|(Q_0)_\xi|\le6Q_0$, the positive model time obeys
$|\partial_\xi\log J_0|\le3$. Starting from the time at the
physical label, $J_0(X,\delta)\le12$, the shift costs at most
$12(e^{3d_\xi}-1)\le48d_\xi$. The last inequality uses
$3d_\xi<\log(4/3)$. The finite-time value comparison and phase
offset retain the stage 25 bound at the physical label.
On the recentered label $X_0$ the exact event width lies
between the two inherited trial widths, so the intervening
model levels are in $[s-1/4,s+1/4]$. Dividing by $m/R$ gives

$$
d_v\le \frac{B_r}{m}Rb+
\frac{12(3M_0+16L_T)/(15/16)+48\cdot12}{m} R^3b^2 .
$$

Here $B_r,M_0,L_T$ are the inherited endpoint, time-comparison
and period constants. The original support guards are retained.
The improved root bound feeds both density and source-speed
composition.

## The polar edge in integrated norm and nonnegative selection

Let $z_0(t)$ be the model polar cosine. The bound
$|z_\kappa-z_0|\le6000e$ implies
$|z_\kappa^2-z_0^2|\le d=12000e$. Write $S_c=\sin^2 c$.
Bracket the exact cap half-width using the square roots
$\sqrt{(S_c-z_0^2\pm d)_+}$, followed by the arctangent factor
$1/\cos c$ and clipping to $[0,c]$. Both profiles remain
unimodal with total variation at most $2c$. Their difference
from the limiting profile is supported inside $|z_0|\le1/2$
since $S_c+d<1/4$. There the limiting relation

$$
\frac{dt}{dz_0}
=\frac1{T_0\sqrt{3-6z_0^2-z_0^4}}<2
$$

makes the square-root edge integrable in displacement. In fact

$$
\int_{\mathbb R}\sqrt{(S-z^2)_+}\,dz=\frac{\pi}2 S,
\qquad S\ge0.
$$

Arctangent and clipping are Lipschitz with constant one,
and $\sec c<1.1$. Each perturbed mean half-width divided by
$\pi$ therefore differs from $p_c$ by at most
$1.1d\le15000e$. This replaces the uniform square-root loss
$10^4Rb$ by a quadratic integrated error. The outer guard
$15000e<0.01$ and $p_c<0.04$ give each bracketed mean
$\bar q\le0.05$.

For either bracket apply the stage 25 periodic primitive to
weight $W=\Phi_t/\omega$. It gives
$|\int W(\chi-q)dt|\le P$ with $P=16/\omega$.
Positivity then yields

$$
\left|\int\chi\,dt-\bar q\right|
\le\frac{2\eta\bar q+P}{1-\eta}.
$$

For the upper bound, bound $(1-\eta)\int\chi$ by
$(1+\eta)\bar q+P$. Reverse the roles of $1\pm\eta$ for
the lower bound. The endpoint checks $\eta<1/4$ and
$P<0.001$ therefore give a speed fee of $2\eta/15$ and a
primitive fee of $4P/3$. They also bound the exact cap
occupation above by $(1.25\cdot0.05+0.001)/0.75<0.1$.
In replacing the true density by the geometric leading
density, multiply its relative error by this occupation upper.

Each of the two omitted area tails, the exact and the model,
is bounded by half the inherited area-plus-midpoint tail,
with the separate fixed-far amplitude added on the exact side.
The source difference is bounded by the larger nonnegative
mass. The source assembly uses the resulting half tail and
retains the entire fixed-far fee. All absolute powers of $R$
and $b$ reduce to initial endpoint checks on the affine growth
windows by the stage 25 argument. For the recentered speed,
both $h$ and $\eta_E$ decrease, and so do their normalized bounds
after division by $b^{1/2}$. The factors $e^h$,
$(e^h-1)/h$, and $(1-\eta_E)^{-1}$ also decrease.

The source search uses the improved first clock comparison below.
The geometry search assembles its own independent error budget.
Neither search certifies an optimum over all window laws.

## A first derivative clock error of order $b^2R$

To compare the finite first clock derivative, add the same scaled
sextic $b^2u^6$ to both quartics first. The stage 22 interpolation
bounds hold with the larger base $Q_0+b^2u^6$, because the chart
derivatives of the added term are zero. Every relative derivative
bound and comparison on the linear interpolation is still valid
with this base. Its inverse square root is bounded by $Q_0^{-1/2}$.

The remaining model sextic difference in the first derivative
has absolute bound

$$
\frac34\frac{b^2u^6 (Q_0)_v}{Q_0^{5/2}}.
$$

For $u\le R$, $(Q_0)_v\le2 Q_0$ makes this at most $3b^2/16$.
For $u\ge R$, $A_v\le80 U_* R^2$ and $B_v\le60R^2$,
where $p\le U_*<40$. The quartic lower $4u^4$ gives the
integrable bound $(3/128)b^2(80 U_* R^2/u^4+60R^2/u^2)$.
With both legs, the integrated sextic term is less than
$[3/4+45/8+(5/2)U_*/R^2]b^2R<7b^2R$.
The model derivative omitted past $V_j/b\ge2/b$ is below
$b^3R^2$ across both legs, by direct integration of
$(A_v+B_vu^2)/(16u^6)$. The physical endpoint derivative
$|V_{j,v}|<120b^2$ follows from the label drift and
$P\le4\sqrt{1395}<150$, $|P_v|\le3P$.
Since the physical integrand is at most $1/(2u^2)$, its
moving endpoint terms add at most $60b^3$.

The stage 25 additive first clock term can therefore be
replaced by $12b^2R$ in $b\Lambda_v$, retaining all quartic,
period and phase comparisons. The bound for the undifferentiated
clock, which locates the width, remains the stage 25 one.
Division by the model slope lower $m/R$ makes the new
additive term proportional to $b^2R^2$. The common geometry search updates only this slope term and
retains the support guards. A separate search for area and
isolated midpoint uses one core density error instead of two.
It uses half of the tail because the physical and model omitted
masses are nonnegative and each has that upper. The original
absolute functional retains both core errors and the full tail.
[Clock certificate](results/clock.json)
