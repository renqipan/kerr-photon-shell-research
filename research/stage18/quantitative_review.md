# Quantitative review of the uniform power-remainder draft

This review separates verified estimates from the remaining hypotheses
in [the stage-16 draft](../stage16/growing_windows.md). It supplies
explicit ordinary radial C3 constants and improves the model phase
slope. It does **not** certify a numerical exponent, amplitude, or spin
threshold for the complete geometric or fixed-azimuth source remainder.

## 1. A polynomial model phase slope

Put $H=X+X^{-2}$, $v=\log\delta$ and let

$$
\delta=\frac{p^2(p+H)}{p+X},\quad
Q=A+B u^2+4u^4,\quad A=4(3p^2+2Hp-\delta),\quad B=12p+4H.
$$

Since $1\le d\log\delta/d\log p\le2$, $p/2\le p_v\le p$.
The positive decomposition

$$
A=8p^2+4(H+X)p+4(H-X)\frac{Xp}{p+X}
$$

implies $A_v\ge2p(H+p)$ and $A_v\le2A$; also $0<B_v\le B$.
On $\sqrt p\le u\le2\sqrt p$ one has
$Q\le124p(H+p)$ and $X+p+u^2\le X+5p$. Therefore

$$
J_0=\frac4{T_0}\int_0^\infty Q^{-1/2}\,du,\qquad
\frac4{T_0\,124^{3/2}\sqrt{H+p}}\le-J_{0,v}\le J_0.
$$

For $\Psi_0=8\int_0^\infty[(X+p+u^2)\sqrt Q]^{-1}du$, retain
the derivative of $Q^{-1/2}$, rather than just the derivative of the
extra phase denominator. This gives the stronger bound

$$
-\Psi_{0,v}\ge
\frac8{124^{3/2}(X+5p)\sqrt{H+p}}.
$$

It avoids the exponentially small factor $p$ in the older lower bound.
If $R\ge2$, $X\in[R^{-1},R^2]$, and $J_0\in[1/2,12]$, then
$p\le U=\sqrt{D}$ with
$D=[2C_K/(T_0/2)]^4$, $C_K=\Gamma(1/4)^2/(4\sqrt\pi)$.
Using $H\le2R^2$ and $-J_{0,v}\le12$ gives

$$
\frac{\Psi_{0,v}}{J_{0,v}}\ge\frac{c_\Phi}{R^3},\qquad
c_\Phi=\frac8{12\,124^{3/2}(1+5U)\sqrt{2+U}}
\ge4.107572993364\,10^{-7}.
$$

The signs of both derivatives are negative, so the ratio is positive.
The inequality holds on the full model window. Four MP80 positive
integrals provide independent point diagnostics, not the proof of
the uniform statement. This result improves a model denominator;
the exact critical chart still needs a quantified perturbation bound
before it inherits this lower bound.

## 2. Root-normalized coefficient jets with explicit constants

Fix the ordinary physical $x$ and put
$z=\kappa^2/x^2$, $S=\rho+x+z$,
$q=\rho/S$, $t_0=\rho/(\rho+x)$ and
$e=w(\rho+x)/(\rho^2S)$. The root identity in
[stage 9](../stage9/整数单阶全壳的直接导数下界.md) proves
$|e-1|\le16S$ for $S\le2^{-20}$.
Let $a=A/(4r\rho S)$, $b_0=B/(4rS)$, $r=1+x$.
The rational identities implemented in `normalized_jets.py` give
$R_1=\rho_v/\rho=(\ell_0-\alpha e^2)/a$ with
$\ell_0=1+\rho q/(4r)$, $\alpha=St_0^2J/(4r)$. The exact ODE is

$$
\rho_v=\rho R_1,\quad q_v=q(1-q)R_1,\quad
(t_0)_v=t_0(1-t_0)R_1,\quad
e_v=e[1-(2+q-t_0)R_1].
$$

There is no division by $\rho$ or $S$ in the evaluated rational
expressions. Model normalized jets are obtained by setting
$x=z=\rho=0$, $e=1$ while retaining the model ratios $q,t_0$.
The model log-width slope in $[1,2]$ implies
$|\log(\rho/p)|\le32S$; the logistic ratios then satisfy
$|q-q_{\rm model}|,|t_0-t_{0,\rm model}|\le8S$.
Together with $|a-(2+q-t_0)|\le32S$ and
$|b_0-(1+2q)|\le8S$, direct products bound the zeroth coefficient
relative errors by $512S,256S,S$ for $A,B,C$ respectively.

We evaluate third-order $v$ jets and one scaled state derivative on
36 interval cubes covering $0\le q\le t_0\le1$. The other variables
range over $[0,2^{-20}]$, $e\in1+[-16,16]2^{-20}$.
The line from a physical state to its model state stays in this cover.
Its derivatives divided by the fixed physical $S$ lie in
$[0,1]^3\times[-8,8]^2\times[-16,16]$. Thus the dual derivative
is a genuine mean-value bound rather than a sampled maximum.
All denominators are checked positive on every cube.

The certificate gives, for $0\le j\le3$ and $C_i\in\{A,B,C\}$,

$$
\frac{|\partial_v^j(C_i-C_{i,0})|}{C_{i,0}}
\le C_\epsilon S,\quad C_\epsilon\le13649.505650521,
\quad \frac{|\partial_v^j C_i|}{C_i}\le J_*\le14.862693709.
$$

In the first denominator $C_{i,0}$ denotes the positive **zeroth-order
model coefficient**, not its $j$th derivative. The second bound is
understood at the base point of the normalized jet. The code uses
the more precise per-order witnesses; these rounded values are for
reading. Since $C_\epsilon2^{-20}<1/2$, no smaller scale threshold
is required for the relative half-error condition. Six independent
MP80 exact-root differentiations check the ODE jets, including moving
endpoint root derivatives, through order three.

## 3. Relative radial perturbation lemma and finite examples

In scaled ordinary coordinates write

$$
Q_b=A_b+B_bu^2+C_bu^4+b^2u^6,\quad
Q_0=A_0+B_0u^2+4u^4,\quad b=\kappa^{1/3}.
$$

Suppose the first three coefficient differences divided by the
corresponding zeroth model coefficients are at most
$\varepsilon=C_\epsilon S<1/2$. The preceding normalized derivative
bounds give $|\partial_v^jQ_\theta|/Q_\theta\le2(J_*+1)$ on the
linear interpolation, $j\le3$. Differentiating the inverse-square-root
formulas once along that interpolation gives the conservative constant

$$
C_{\rm rel}=256[1+2(J_*+1)]^3\le8972105.159.
$$

For any fixed $L$ and $j\le3$,

$$
\int_0^L|\partial_v^j(Q_b^{-1/2}-Q_0^{-1/2})|du
\le C_{\rm rel}\left[\varepsilon\int_0^LQ_0^{-1/2}du
+\frac{b^2L}8\right].
$$

Indeed $Q_\theta\ge Q_0/2+\theta b^2u^6$; the coefficient
replacement terms are controlled by $\varepsilon Q_0$, and the
sextic replacement by $b^2u^6/Q_0^{3/2}\le b^2/8$.
The derivative-polynomial coefficients sum to less than the displayed
$C_{\rm rel}$, including the factors from $Q_0/2$.
This relative argument avoids an exponentially small absolute lower
bound for $A_0$.

For an explicit check, set $K=2(J_*+1)$ and
$h=\partial_\theta Q_\theta$. Then
$|\partial_v^j h|\le\varepsilon Q_0+b^2u^6$ for $j\le3$.
Differentiating $F$, $-Fz_1/2$,
$F(3z_1^2/4-z_2/2)$ and
$F(-15z_1^3/8+9z_1z_2/4-z_3/2)$, where $z_j=Q_\theta^{(j)}/Q_\theta$,
bounds each interpolation derivative by
$24(1+K)^3F|h|_*/Q_\theta$ with
$|h|_*=\varepsilon Q_0+b^2u^6$.
Since $Q_\theta\ge Q_0/2$, the extra factor is at most
$2\sqrt2Q_0^{-1/2}(\varepsilon+b^2u^6/Q_0)$.
The constant $256(1+K)^3$ exceeds $48\sqrt2(1+K)^3$.

For two legs with $2\le V_j\le6$, the fixed-endpoint normalized
radial-time error is at most

$$
C_{\rm rel}\varepsilon T_0s_{\max}
+C_{\rm rel}bV_{\max}/2
+10(1+J_*)^3b/V_{\min}.
$$

The last term bounds the model tails. The explicit third-order
endpoint formula in stage 16 is added using the certified relative
root jets to bound $V_j',V_j'',V_j'''$. For $X\in[1/8,64]$,
$s\in[1,6]$, and the extended model levels $[1/2,12]$, the physical
root comparison gives $S\le b^2(2\cdot8^2+4U)$. The resulting
uniform **normalized two-leg radial-time C3** bounds are

| $\kappa$ | Upper error |
|---|---:|
| $10^{-24}$ | 0.318830046532 |
| $10^{-27}$ | 0.027430945925 |
| $10^{-30}$ | See binary certificate; approximately 0.00270 |

These are useful explicit radial amplitudes, but very conservative
spin thresholds. They are not relative single-order area errors and
omit angular period, screen prefactors, event inversion, critical
label drift and complementary tails. A moderate-spin accuracy claim
does not follow.

## 4. Independent review: what still prevents an effective full theorem

The draft's exponential-growth induction can establish existence of
some positive geometric remainder power **conditional on its cited
uniform analytic estimates**. Its $R=\gamma\log(1/b)$ argument does
not identify the constants $A,B,M,c$ needed to evaluate $\gamma$,
nor a lower bound $c_*$ for the leading coefficient. It therefore
does not yet give a usable numerical exponent or amplitude.

The following obligations remain after the improvements above:

1. Quantify the exact critical observer solve and its mixed $x,v$
   derivatives through the required orders on the growing window.
   The ordinary fixed-$x$ normalized ODE does not bound this drift.
2. Bound the screen determinant, polar period and unwrapped azimuth
   derivatives with explicit constants, then propagate them through
   the event inverse. A polynomial model phase slope alone is
   insufficient for an exact source-phase estimate.
3. Quantify the pointwise near-shell single-order envelope, its
   exponential tail prefactors, the far geometric cumulative bound,
   and the positive leading-coefficient minimum uniformly over the
   chosen parameter family. Existence and grid minima are different.
4. Supply a far-region **midpoint-density** majorant for the same
   reference label, including its outer sheet and chart boundaries.
   The far geometric area alone cannot control an isolated midpoint
   density. The full-shell inverse-phase BV functional diverges at
   the known stationary point; its extension is not a substitute.

The draft correctly distinguishes these latter two tails. Our finite
common-label coverage and hybrid physical cap budget reduce the
finite-parameter gap but do not prove its asymptotic far-functional tail.

There is a transparent **conditional** route to an explicit exponent.
If future estimates establish, with known constants and some fixed
$P,Q,B$, the normalized error bound

$$
C_0b(1+R)^P+C_1(1+R)^Qe^{-cR}
+C_2b^{-m}e^{-c'/b},\qquad b(1+R)^B\le d,
$$

then choose $R=A\log(1/b)$, $A\ge\max(1,2/c)$.
For $t=\log(1/b)\ge1$, $1+At\le(1+A)t$, and
$t^M e^{-t/2}\le(2M/e)^M$ (with value 1 for $M=0$).
The first two terms are bounded by an explicit multiple of $b^{1/2}$.
Write $K_M=(2M/e)^M$, with $K_0=1$, and
$L_m=[(m+1/2)/(ec')]^{m+1/2}$. The third term is at most
$C_2L_mb^{1/2}$ by maximizing in $1/b$. After division by a
proved $c_*>0$, a conditional amplitude is

$$
C_*=[C_0(1+A)^PK_P+C_1(1+A)^QK_Q+C_2L_m]/c_*.
$$

If the hypothesized estimates hold for $t\ge t_{\rm dom}$, one
conditional threshold is $\kappa_0=e^{-3t_0}$, where

$$
t_0=\max\left\{t_{\rm dom},1,2/A,
2\log\frac{(1+A)^BK_B}{d}\right\}.
$$

These expressions would give the relative bound
$C_*\kappa^{1/6}$ with computable amplitude and threshold once
their input constants are certified.
**Its hypotheses, especially polynomial exact-window constants, have
not all been certified here.** Consequently $1/6$ is a conditional
target, not a reported full-shell remainder exponent.

All three full-shell effective flags in `results/validation.json`
remain false. The next step is to certify the missing exact-window
and tail constants, rather than assigning decimal values to the
draft's existential constants.
