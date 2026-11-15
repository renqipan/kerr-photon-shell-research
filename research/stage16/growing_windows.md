# Growing windows and a relative power remainder for geometric area

This is an analytic proof draft. It uses the exact Kerr formulas and the
single-order domination theorem in [stage 9](../stage9/整数单阶全壳的直接导数下界.md).
It does not independently re-prove that theorem. No finite-spin error
constant, optimal exponent, or full-shell inverse-phase BV bound follows.
The numerical certificates in this stage are separate statements.

Fix $b=\kappa^{1/3}$, $s=bn\in[s_0,s_1]\Subset(0,\infty)$, a fixed
common band $0<w\le w_0\le0.01$, and $R_o=30,R_s=10$. The observer
family is either $i\in[50^\circ,85^\circ]$, or
$i=i_*+b^2\nu$, $|\nu|\le V$. All constants below may depend on these
fixed compact families. They are independent of $n,b$, and the window.

## 1. An explicit third-order radial perturbation bound

Here $v=\log\delta$ is a parameter, not the integration variable $u$.
Let

$$
Q_b=A_b+B_bu^2+C_bu^4+b^2u^6,\qquad
Q_0=A_0+B_0u^2+C_0u^4.
$$

Suppose $A_b,A_0,C_b,C_0\ge a>0$, $B_b,B_0\ge0$, and, through
three $v$ derivatives, each individual coefficient is bounded by $K$ and
each corresponding coefficient difference by $\varepsilon$. These
hypotheses must hold on the entire parameter set. Put

$$
D=64a^{-3/2}(1+2K/a)^3.
$$

For every fixed upper limit $L\ge0$ and $0\le j\le3$,

$$
\int_0^L\left|\partial_v^j Q_b^{-1/2}
-\partial_v^j Q_0^{-1/2}\right|du
\le D(2\varepsilon+b^2L).
$$

To prove this, interpolate the three coefficients linearly, while adding
$\theta b^2u^6$. Every intermediate denominator is at least
$a(1+u^4)$. Its first three $v$ derivatives are bounded by
$2K(1+u^4)$. The derivative formulas have coefficients
$-1/2$; $3/4,-1/2$; and $-15/8,9/4,-1/2$. Differentiate each formula
once in $\theta$, and integrate in $\theta$. The sum of coefficient
replacement terms is bounded by $14(2\varepsilon/a)(1+2K/a)^3$;
the denominator replacement terms by
$18(1+2K/a)^3[2\varepsilon/a+b^2u^6/(a(1+u^4))]$.
The stated $D$ dominates both contributions. Finally use

$$
\int_0^\infty(1+u^4)^{-1/2}du\le2,\qquad
\frac{u^6}{(1+u^4)^{3/2}}\le1.
$$

The first integral follows by splitting at one. Thus the sextic
perturbation costs $O(b)$ on an interval of length $O(1/b)$, even
though it is not a uniformly small relative perturbation there.

For two finite-radius legs with fixed upper limits $V_j/b$,
$V_{\min}\le V_j\le V_{\max}$, each with the radial prefactor two,
the total $C^3_v$ error is at most

$$
4D(2\varepsilon+V_{\max}b)
+\frac{20(1+2K/a)^3b}{\sqrt a V_{\min}}.
$$

The last term bounds all three derivatives of the two omitted cubic
tails: each derivative integrand is at most
$5(1+2K/a)^3/(\sqrt a\sqrt{1+u^4})$.
This formula applies
to differentiated integrands at a fixed cutoff. For moving endpoints,
the endpoint terms must also be included. If
$|\partial_v^j V_k|\le M b^2$ for $1\le j\le3$, an additional upper
bound, valid for all three derivatives and $b\le1$, is

$$
\frac{4b^3}{\sqrt a}
\left[\frac{10(1+2K/a)^2M}{V_{\min}^2}
+\frac{30(1+2K/a)M^2}{V_{\min}^3}
+\frac{42M^3}{V_{\min}^4}\right].
$$

Indeed, positivity of the coefficients gives
$|Q_u/Q|\le6/u$, $|Q_{uu}/Q|\le30/u^2$.
Consequently $|F_u|\le3/(\sqrt a u^3)$,
$|F_{uu}|\le42/(\sqrt a u^4)$,
$|F_{vu}|\le7(2K/a)/(\sqrt a u^3)$, and
$|F_{vv}|\le2(1+2K/a)^2/(\sqrt a u^2)$, with $F=Q_b^{-1/2}$.
Substitute these bounds in the exact third endpoint derivative

$$
3F_{vv}L'+3F_{vu}(L')^2+F_{uu}(L')^3
+3F_vL''+3F_uL'L''+FL'''.
$$

This proves a quantitative $C^3$ version of the compact radial
convergence argument, including endpoint motion.

## 2. The model width cannot become doubly exponentially small

Use the ordinary window $R^{-1}\le X\le R^2$, $R\ge2$; it also
contains the critical model window $0\le Z\le R$ after changing fixed
constants and, if necessary, rescaling $R$. The latter assertion follows
from the increasing equation defining $X_\nu(Z)$ and its $X\asymp Z^2$
large-$Z$ behavior, uniformly for bounded $\nu$.

For a model event level in $[s_0/2,2s_1]$, let its width be $d$ and
positive cubic root be $p$. The earlier width bound gives
$d\le D_*$ and $p\le U:=\sqrt{D_*}$. Also

$$
d=\frac{p^2(p+H)}{p+X},\quad H=X+X^{-2},\quad
A_0=4(3p^2+2Hp-d),\quad B_0=12p+4H.
$$

Here $H\le2R^2$ and $p+H\le(2+U)R^2$. If $p\le1$ and
$\sqrt p\le u\le1$, then

$$
A_0+B_0u^2+4u^4\le28(2+U)R^2u^2.
$$

Since the two-leg model time is $J_0=(4/T_0)\int_0^\infty
(A_0+B_0u^2+4u^4)^{-1/2}du$, it follows that

$$
J_0\ge\frac{2\log(1/p)}{T_0\sqrt{28(2+U)}R}.
$$

Set $c_0=T_0\sqrt{28(2+U)}s_1$. The model event root therefore satisfies

$$
p\ge e^{-c_0R},\qquad d\ge p^2\ge e^{-2c_0R}.
$$

For $p\ge1$ these inequalities remain true. In particular,
$A_0\ge4p(p+H)\ge4e^{-c_0R}$, since $H\ge1$.
All these are uniform bounds, not extrema from a numerical grid.

The model coefficients and their first three log-width derivatives grow
at most polynomially in $R$. One way to check the derivative claim is
to use

$$
\frac{d\log d}{d\log p}=2+\frac p{p+H}-\frac p{p+X}\in[1,2].
$$

Differentiating this rational equation three times bounds each
$|\partial_v^j p|$ by $C_jp$. Every derivative of
$p/(p+H)$ and $p/(p+X)$ is a polynomial in these two numbers and the
inverse displayed slope, all of which lie in fixed bounded intervals.
The formulas for $A_0,B_0$ now give polynomial bounds directly.

## 3. Why the exact growing-window constants have exponential bounds

Call a quantity tame when its absolute value is at most
$C R^m e^{cR}$. A positive denominator is admissible when its inverse
is tame. Finite sums, products, quotients by admissible denominators,
and a fixed number of square-root derivatives preserve this property.
The induction is finite here: root derivatives through order three,
coefficient derivatives through order three, and density derivatives
through order two. No limit in the derivative order is taken.

There are two implicit steps; neither may be replaced by an appeal to
compactness alone:

* After $x=b^2X,w=b^4\delta,\rho=b^2P$, the normalized exact potential is
  $4[P^3+HP^2-\delta P-X\delta]+b^2\mathcal R_1$.
  On the above boxes, $\mathcal R_1$ and its required derivatives have
  polynomial bounds in $R$; its coefficients involve only $X,X^{-1}$,
  bounded $\delta$, and $\sqrt{1+b^2X},\sqrt{1-b^6}$.
  On a sufficiently small relative neighborhood of $p$, the cubic root
  slope has a tame positive lower bound. Uniform sign brackets at the
  two ends, followed by implicit differentiation, give a unique nearby
  exact outer root and a $C^3_v$ coefficient difference
  $\varepsilon\le Cb^2R^m e^{cR}$.
  To see that the bracket size can be chosen tame, bound the second
  polynomial derivative by a polynomial in $R$, and take the root
  neighborhood radius smaller than both $p/2$ and the first derivative
  lower bound divided by twice this second derivative bound.
  Its inverse is tame by Section 2. The exact residual is
  $O(b^2\operatorname{poly}(R))$, so the two endpoint signs hold when
  $bR^m e^{cR}$ is sufficiently small. The previous positive-root
  comparison identifies this root with the scattering branch.
* In the critical chart, the normalized observer equation has limiting
  derivative $\partial_X(\Theta_o/b^2)=8H/X\ge8$.
  Its $b^2$ remainder has polynomial derivative bounds on the window.
  The same sign-bracket argument gives a tame inverse, including at
  $Z=0$, and $\partial_v^jX=O(b^2R^m e^{cR})$ for $1\le j\le3$.

The root-following coefficients remain positive on those brackets.
Their lower bounds have tame inverses. Section 1 therefore gives
$C^3_v$ error $CbR^m e^{cR}$ for the normalized finite time. The
finite-radius endpoints are bounded away from zero; their width
derivatives are $b^2$ times tame quantities, as required there.

For completeness, the other inputs have the same property. The angular
parameters stay in a fixed neighborhood of $(a,\ell,\eta)=(1,2,3)$,
where the elliptic kernels and their parameter derivatives are bounded.
The ordinary observer latitude remains separated from the polar fold.
The critical complementary amplitude contains the regular factor $bZ$;
it requires no division by $Z$. The normalized screen determinant is a
finite expression in these parameters and positive separated observer
radial denominators. The factor $\sqrt{\Theta_o}=bZ$ cancels before
the critical density is evaluated. The remaining inverse
$\Theta_x$ is admissible by the preceding lower bound. Thus these
operations introduce no new unbounded exponential of a tame quantity.

The model logarithmic event slope has the stronger lower bound

$$
-\partial_vJ_0\ge
\frac{2}{T_0\,124^{3/2}\sqrt{H+p}}\ge\frac{c}{R},
$$

from stage 6. The event equation is
$bE=s+b(j_\sigma-1/2+t)$, with bounded initial phase. Using this
slope, the uniform implicit inversion in $v$ and its density Jacobian
preserve tame constants. Enlarge $[s_0,s_1]$ to $[s_0/2,2s_1]$
when making the brackets; this contains all phase shifts for small $b$.

Consequently there are finite $A,B,M,C,c>0$ such that, whenever
$bR^M e^{BR}\le c$, the normalized exact density $f_b$ and the
limiting, phase-independent density $f_0$ obey

$$
\int_{W_R}\int_0^1|f_b-f_0|\,dt\,d\ell
\le CbR^M e^{AR}.
$$

The window measure is absorbed into $R^M$. The same finite induction
and the curvature identity in stage 14 bound the local midpoint
functional by $Cb^2R^M e^{AR}$ after the corresponding area
normalization. This is an exponential growth bound, not a claim of
polynomial growth or a practical numerical amplitude.
The fixed constant $c$ is also decreased to ensure the inherited
$h<h_0(D_*)$ and $D_*b^4\le w_0$ conditions on this entire window:
$h=b^2H\le2b^2R^2$. These restrictions concern existence for
sufficiently small $b$, not the benchmark spin $10^{-3}$.

## 4. Which tails this actually controls

The stage-9 local single-order density envelope holds pointwise in
event phase. In the region $h<h_0(D_*)$, it is a constant times
$H^{3/2}d_q(X)/X$ in ordinary coordinates, and
$\sqrt H\,d_q(X_\nu(Z))$ in the fold chart, for a fixed $q>0$.
The explicit exponential width bounds of stage 6 imply

$$
\int_{W_R^c,\,h<h_0}\sup_t f_b(\ell,t)\,d\ell
+\int_{W_R^c}f_0(\ell)\,d\ell
\le C R^M e^{-cR}.
$$

For example, the ordinary endpoints give exponentials in $1/X$ and
$\sqrt X$; the chosen endpoints $1/R,R^2$ give $e^{-cR}$ at both
ends. A change of variables reduces the remaining factors to integrals
of polynomials times exponentials. In the critical chart $X\asymp Z^2$
gives the same conclusion. This proves tails for the local original
midpoint functional as well: if $0\le f_b(\ell,t)\le H(\ell)$,
then its symmetrized absolute midpoint deviation is at most $H(\ell)$.
The midpoint density and any source selection bounded by one have the
same local tail majorant.

The entire $h\ge h_0$ geometric single-order area is bounded by
$Cb^{-m}e^{-c/b}$ from the earlier cumulative comparison. It also
bounds actual cap-minus-average discrepancy there, because both
selection functions lie in $[0,1]$. It does **not** automatically bound
the original midpoint functional there: a midpoint value is not bounded
by a phase-integrated area. That last functional tail remains open.
The divergent inverse-phase BV functional identified in stage 15
cannot be assigned this area tail either.

## 5. Geometric globalization and the finite-parameter leading error

Let $\alpha_0=7$ for ordinary observers and $\alpha_0=6$ for the
critical family, and let $C(s,a)>0$ be the leading coefficient defined
in stage 12. Combining the two actual area tails with Section 3 gives

$$
\left|b^{-\alpha_0}\Omega_{\kappa,n}(a)-C(bn,a)\right|
\le C\left[bR^M e^{AR}+R^M e^{-cR}+b^{-m}e^{-c'/b}\right].
$$

Choose $\gamma=[2(1+A+B)]^{-1}$ and $R=\gamma\log(1/b)$.
For sufficiently small $b$ the window admissibility condition holds.
Both logarithmic factors can be absorbed by halving the smaller positive
power. With

$$
\eta=\frac12\min\{1-A\gamma,c\gamma\}>0,
$$

the right side is $O(b^\eta)$. The positive continuous coefficient
has a positive minimum on the fixed compact parameter family, as proved
in stage 12. Division gives

$$
\sup_{s_0\le bn\le s_1,\,a\in\mathcal P}
\left|\frac{\Omega_{\kappa,n}(a)}
{\kappa^{\alpha_0/3}C(bn,a)}-1\right|
\le C_*\kappa^{\eta/3}.
$$

This closes an **existence-of-a-power geometric remainder**, relative
to the inherited exact formulas and stage-9 domination theorem. It
does not produce a reported decimal exponent or an effective useful
spin threshold. In particular it does not upgrade finite benchmark
numbers to uniform accuracy certificates.

For the azimuth-averaged cap, the angular parameter error is $b^2$
times a tame quantity. The function
$\beta(u)=\arccos(\cos c/\sqrt{1-u})_+$ is locally $1/2$-Hölder
on the relevant physical latitude interval: its only edge is a square
root and the sine stays away from zero on cap support. Hence replacing
the exact angular distribution by its limiting one costs at most
$CbR^M e^{AR}$, after enlarging the fixed constants. The same argument
proves a power remainder for its leading coefficient $p_SC(bn,a)$.
This is an averaged quantity. It does not by itself control the actual
fixed-azimuth cap. The additional source-phase argument is given next.

## 6. A quantitative source-phase estimate on the growing near-shell window

This section uses the unwrapped real azimuth, so large phase values
are never treated as random. Define $Y=X+p+u^2$ and

$$
\Psi_0(X,\delta)=8\int_0^\infty
\frac{du}{(X+p+u^2)\sqrt{A_0+B_0u^2+4u^4}}.
$$

The factor eight includes both legs and the leading radial azimuth
factor $2/(b^2Y)$. Every $v$ derivative through order two is tame:
$X\ge1/R$, $p\ge e^{-c_0R}$, and the denominator has the positive
coefficient bounds already proved. The integrands and their derivatives
are bounded by a tame multiple of $(1+u^4)^{-1/2}$.

There is also a uniform nonzero lower bound, which a mere boundedness
argument would not supply. The identity

$$
A_0=8p^2+4(H+X)p+4(H-X)\frac{Xp}{p+X}
$$

shows $\partial_vA_0>0$; also $\partial_vB_0>0$ and
$\partial_vp\ge p/2$. Retain only the derivative of $1/Y$ on
$\sqrt p\le u\le2\sqrt p$. There
$Q_0\le124p(H+p)$ and $Y\le X+5p$, giving

$$
-\partial_v\Psi_0\ge
\frac{4p}{\sqrt{124}\sqrt{H+p}(X+5p)^2}
\ge cR^{-m}e^{-c_0R}.
$$

The previously obtained tame upper bound on $|J_{0,v}|$ therefore
gives an admissible positive lower bound for
$\Psi_{0,v}/J_{0,v}$. This is uniform over the entire window and
the specified compact event-level family.

The exact radial-phase perturbation has the same controlled growth.
Let $P_b$ be the exact scaled outer root and put $Y_b=X+P_b+u^2$.
The exact radial azimuth factor, multiplied by $b^2$, is

$$
H_b=\frac{a[2Y_b+b^2(Y_b^2-L_b)-2b^4]}{Y_b^2-b^2},
\quad
L_b=-X^2+2/X+\delta\sqrt{1+b^2X}(1-b^2X/2).
$$

This follows by substituting the exact $a\ell=2+b^4L_b+b^6$
and $r_{\rm ray}=1+b^2Y_b$ in
$a(r_{\rm ray}^2+a^2-a\ell)/\Delta$.
For $bR$ sufficiently small, $Y_b\ge X\ge c/R$ and
$Y_b^2-b^2\ge Y_b^2/2$. After subtracting $2/Y_b$, the remainder
and its first two $v$ derivatives are $b^2$ times tame quantities,
uniformly even for $u$ up to $V_j/b$: the potentially large $Y_b^2$
in the numerator cancels against this same denominator. Replacing
$P_b$ by $p$ costs another $b^2$ times a tame quantity.
Apply Section 1 to the remaining radial denominator. The omitted
limiting phase tail is at most a tame multiple of $b^3$, and moving
endpoint terms are tame multiples of $b^3$ or smaller. Thus the
normalized radial phase has $C^2_v$ error $CbR^m e^{cR}$.

The angular contribution does not spoil this estimate. With the full
radial numerator used above it includes the term $-a\Lambda$; moving
that term to the radial partial-fraction formula changes neither the
estimate nor $\Psi_0$. On these
windows $u_+$ stays in a fixed neighborhood of its limiting value
in $[0.45,0.48]$, so the source azimuth kernel
$\ell/(1-u_+\operatorname{sn}^2)-a$ and its first two polar-phase
derivatives are bounded. Its unwrapped primitive has at most linear
growth in phase. The accumulated complete periods contribute
$O(n)=O(b^{-1})$. Differentiating a terminal polar phase gives
$E_v=O(b^{-1}\operatorname{tame}(R))$ and
$E_{vv}=O(b^{-1}\operatorname{tame}(R))$; two chain-rule derivatives
of the bounded periodic kernel are consequently at worst
$O(b^{-2}\operatorname{tame}(R))$. Coefficient derivatives and the
initial observer phase have the tame bounds from Section 3.
Multiplication by $b^3$ makes the angular $C^2_v$ contribution
$O(b\operatorname{tame}(R))$. This argument uses the smooth polar
phase primitive, not a singular amplitude derivative at a turning point.
It applies on the complete canonical event strip.

In the critical chart the extra $X_v$ terms are $b^2$ times tame
quantities, so they obey the same bounds. We have proved

$$
\|b^3\Phi-\Psi_0\|_{C^2_v}
\le CbR^m e^{cR}.
$$

Decrease the smallness constant and enlarge the window growth exponent
as necessary so that this error is smaller than half the displayed
positive model derivative. Chain-rule division by $E_v$, using its
admissible inverse, now gives

$$
\Phi_t\ge b^{-2}C^{-1}R^{-m}e^{-cR}>0,
\qquad |\Phi_{tt}|\le Cb^{-1}R^m e^{cR}.
$$

This assertion concerns the growing near-shell window for sufficiently
small $b$. It is consistent with the finite-parameter stationary point
at $x\simeq2$, which lies outside that window. It does not supply a
positive full-shell phase-speed bound.

The polar cosine on cap support remains strictly monotone. At the
limit, support lies in a closed interior polar-phase subinterval since
$\sin c<\sqrt{u_+}$ uniformly. The derivative of the limiting polar
cosine there has a positive lower bound. Exact angular parameters
differ by $b^2$ times tame quantities; their event derivatives and
the corresponding polar-cosine derivative perturbation tend uniformly
to zero under the window smallness condition. The exact cosine is
zero at $t=1/2$ and has one sign on either side. Hence its cap
halfwidth is unimodal, with maximum $c$ and total variation $2c$.

For the density per physical window label,
$|A|\le Cb^{\alpha_0}\operatorname{tame}(R)$ and
$|A_t|\le Cb^{\alpha_0+1}\operatorname{tame}(R)$.
On this window alone, set $B=A/\Phi_t$. The preceding bounds imply

$$
|B|\le Cb^{\alpha_0+2}\operatorname{tame}(R),\qquad
|B_t|\le Cb^{\alpha_0+3}\operatorname{tame}(R).
$$

The finite cap integration-by-parts inequality of stage 8, with
$\|\beta\|_\infty\le c$, therefore yields

$$
b^{-\alpha_0}
|\Omega_{S,W_R}(\phi_0)-\Omega_{\mathrm{av},W_R}|
\le Cb^2R^M e^{AR},
$$

uniformly also in the source azimuth $\phi_0$. A label measure factor
is again absorbed into $R^M$. No full-shell integral of $B$ is taken.

## 7. The full-shell actual cap remainder uses a different functional

Use the hybrid control

$$
\mathcal H_b(R)=E_{\mathrm{az},W_R}
+\Omega_{\mathrm{geom},W_R^c}.
$$

The local term has just been proved finite with tame growing-window
constants. The entire complementary term, including stationary points
and the fixed-$h$ region, has the geometric tail from Section 4.
Both actual cap selection and its average lie in $[0,1]$, so this
hybrid controls their whole-shell difference. In particular its
complementary charge is an actual valid tail for the chosen control
functional, rather than an area tail incorrectly assigned to the old
inverse-phase BV functional or to a midpoint value.

Enlarge $A,B,M$ in Section 5 to include the new phase and BV estimates.
The same logarithmic choice of $R$, with those enlarged constants,
gives a positive exponent $\eta'>0$ such that

$$
\sup_{s_0\le bn\le s_1,\,a\in\mathcal P,\,\phi_0}
\left|\frac{\Omega_{\kappa,n,S}(a,\phi_0)}
{\kappa^{\alpha_0/3}p_SC(bn,a)}-1\right|
\le C_S\kappa^{\eta'/3}.
$$

The average-to-leading error is supplied by Section 5, and $p_S>0$
for this fixed nonempty equatorial cap. Equivalently,
$\Omega_{\kappa,n,S}/\Omega_{\kappa,n}=p_S+O(\kappa^{\eta'/3})$
uniformly on the same compact families. The exponent is existential
and deliberately nonoptimal. This is a proof draft relative to the
inherited exact Kerr formulas, stage-8 cap inequality, and stage-9
domination theorem, with their parameter restrictions unchanged.

The original full-shell inverse-phase functional still diverges, and
the far original midpoint-functional tail is still unproved. Neither
is needed for this hybrid physical-area remainder. Useful explicit
exponents, amplitudes and thresholds, independent review of the proof
chain, and complete finite-parameter all-103 curvature/functional
budgets remain further research tasks.
