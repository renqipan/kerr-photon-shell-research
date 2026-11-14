# Uniform relative remainders: a qualitative globalization argument

This is an analytic research argument using the exact Kerr formulas and the
single-order domination lemma recorded in stage 9. It is not an independent
audit of that lemma. The result below is a uniform $o(1)$ statement on the
specified compact parameter families. No explicit power, computable modulus,
or practical-spin accuracy is asserted.

## Statement and parameters

Set $b=\kappa^{1/3}$ and $s=bn$. Keep $R_o=30$, $R_s=10$, and a fixed
common width $0<w_0\le0.01$. Fix $0<s_0<s_1<\infty$. Consider either
$i\in I=[50^\circ,85^\circ]$, or $i=i_*+b^2\nu$ with $|\nu|\le V<\infty$.
Write $a$ for $i$ or $\nu$, respectively, and define

$$
C(s,i)=K_*(i)[-F'(s)],\qquad
C(s,\nu)=-\partial_s\Phi(s,\nu).
$$

Under the stage-9 single-order envelope and its stated angular domain,
the exact geometric single-order area satisfies

$$
\sup_{\substack{n\in\mathbb N,\;s_0\le bn\le s_1\\a\in\mathcal P}}
\left|\frac{\Omega_{\kappa,n}(a)}{b^p C(bn,a)}-1\right|
\longrightarrow0,
\qquad
p=7\ \text{(ordinary)},\quad p=6\ \text{(critical)}.
$$

Here $\mathcal P=I$ or $[-V,V]$. Comparing to $C(bn,a)$ is essential: replacing
$bn$ by a fixed $s$ without specifying the rounding sequence adds a separate
coefficient error. The theorem excludes fixed $n$, subcritical fixed
inclinations, moving or shrinking sources, and radiation weights.

## Local uniform convergence includes the event derivative

On a fixed compact positive radial-label window put $x=b^2X$,
$w=b^4\delta$, and $\rho=b^2P_b$. The limiting positive cubic root is simple
for $\delta>0$. If $s$ lies in the above compact interval, its limiting
event solution $d_s(X)$ is continuous, positive, and bounded away from zero
and infinity on each such window. This follows from the strictly decreasing
model time, with limits infinity and zero at the two width endpoints.
Compactness supplies a common positive lower bound for $-J_{0,\delta}$.

The exact root-following radial integral, after $u=bv$, is

$$
b\Lambda_j
=2\int_0^{V_j/b}
\frac{dv}{\sqrt{\widetilde A_b+\widetilde B_bv^2+C_bv^4+b^2v^6}},
\quad
\widetilde A_b=A/b^4,\quad\widetilde B_b=B/b^2.
$$

The normalized coefficients and their first $\delta$ derivatives converge
uniformly on compact $(X,\delta)$ sets. The coefficients $\widetilde A_b$,
$\widetilde B_b$, $C_b$ have common positive lower bounds there. Both the
integrand and its first $\delta$ derivative therefore have a common
$C/(1+v^2)$ majorant. For the derivative, bound its numerator by
$C(1+v^4)$ and denominator below by $c(1+v^4)^{3/2}$.
Moving upper-endpoint derivatives tend uniformly to zero: $V_{j,\delta}=O(b^2)$,
and the integrand at $V_j/b$ is $O(b^2)$.
Splitting at a fixed large $v$ proves uniform convergence of the time and
of its first width derivative, without differentiating a cumulative error.

The angular period and the complementary initial-phase formula are smooth
on the compact ordinary domain. In the critical chart, invert
$\Theta_o/b^2=Z^2$; its limiting $X$ derivative is $8H/X>0$.
For bounded $Z,\nu$ this has a common positive lower bound. The complementary
phase is regular also at $Z=0$. At fixed $Z$, $X_\delta=O(b^2)$; the
additional label-drift term consequently tends uniformly to zero in the
normalized event derivative.

The event equation is $b(N+q_\sigma)=s+b(j_\sigma-1/2+t)$.
The bounded initial-phase terms and $t\in[0,1]$ produce a uniform $O(b)$
perturbation. Uniform implicit inversion and the positive limiting slope
give uniform convergence of both the event root and its Jacobian. The
screen kernel converges uniformly after cancellation of the polar fold.
Thus the normalized exact density $f_b(\ell,t;s,a)$ converges uniformly on
every compact label window, including the closed critical edge, to a
continuous density $f_0(\ell;s,a)$ independent of $t$.

## Uniform tails, rather than a pointwise dominated-convergence shortcut

The stage-9 lemma permits a common $D$ and a common smallness threshold
depending on $s_0,w_0,V$, not on $s,n,a$. In its local shell region the
ordinary majorant is a constant times
$H^{3/2}d_{cs_0/2}(X)/X$. In fold coordinates it is a constant times
$\sqrt H\,d_{cs_0/2}(X_\nu(Z))$.
The exponential width bound in stages 6–9 makes these integrable. For
$|\nu|\le V$, $X_\nu(0)$ ranges over a positive compact set and
$X_\nu(Z)$ is comparable to $Z^2$ for all sufficiently large $Z$, with
comparison constants depending only on $V$. The fold envelope can therefore
be replaced by a single integrable function of $Z$.

The remaining fixed-$h$ region has an area bound of the form
$C b^{-m}\exp(-c/b)$ after normalization, uniformly in the angular compact
family. It tends to zero and must be added separately. Let $T(R)\to0$
bound the tails of both the limiting and finite normalized densities, and
let $\eta_R(b)\to0$ be their integrated compact-window difference. Then

$$
\sup_{s,a}|b^{-p}\Omega_{\kappa,n}(a)-C(s,a)|
\le\eta_R(b)+2T(R)+C b^{-m}e^{-c/b}.
$$

First choose $R$, then choose $b$. This order of choices establishes a
uniform absolute $o(1)$ remainder. The limiting coefficient is continuous
and strictly positive on the compact parameter set: the limiting density
is positive on a common nonempty compact label interval. Therefore
$c_*:=\min_{s,a}C(s,a)>0$, and division by $c_*$ proves the claimed uniform
relative $o(1)$ result.

## A full-shell source-discrepancy control without a full-shell BV assertion

For any declared main domain $D$, let $T_D$ bound its entire complementary
geometric single-order area. For the same source on the same shell,
both its exact indicator and its azimuthal average lie in $[0,1]$. Hence

$$
|\Omega_{\rm src}-\Omega_{\rm av,full}|
\le E_{{\rm az},D}+T_D.
$$

The complement term is $T_D$, not $2T_D$: it bounds the integral of the
absolute difference of two numbers in $[0,1]$ over the same complement.
This controls the discrepancy on the full shell. It does **not** bound the
original BV functional on the complement, whose phase-speed denominator
and derivatives require their own estimates.

On fixed compact windows the stage-8 monotone-phase argument is uniform:
the rescaled phase speed has a positive minimum and the normalized first
derivative kernels are bounded. Therefore its relative BV contribution
is $O(b^2)$ on each fixed window, with window-dependent constants. The
positivity is structural, rather than inferred from a phase scan: after
root regularization the leading radial phase kernel is a positive multiple
of $(X+P+v^2)^{-1}Q_0(v)^{-1/2}$. The model root satisfies $P_\delta>0$,
and its post-root coefficients have $A_{0,\delta},B_{0,\delta}>0$.
Indeed the model equation is $P^3+HP^2-\delta(P+X)=0$, with
$D_0=3P^2+2HP-\delta>0$. Thus

$$
P_\delta=\frac{P+X}{D_0}>0,\qquad
\frac{A_{0,\delta}}4
=\frac{3P^2+6PX+2HX+\delta}{D_0}>0,\qquad
B_{0,\delta}=12P_\delta>0.
$$

Here $A_0=4D_0$ and $B_0=4(3P+H)$.
The leading radial phase kernel's width derivative is strictly
negative. Dividing by the negative model event derivative gives a strictly
positive limiting rescaled phase speed. Compactness supplies a positive
minimum. The radial kernels admit two width derivatives on these compact
sets by the same regularization, with an integrable majorant; the horizon
factor is bounded away from zero after scaling because $X+P>0$.
The source cap's active latitude support stays away from the polar turning
endpoints, so its monotone traversal persists for small $b$. These facts
give uniform compact bounds for $b^{-p-2}B$ and its $t$ derivative, which
are exactly the bounds needed in the nonoscillatory BV inequality.
The polar average tends uniformly to the fixed-cap coefficient $p_S$ by
continuity and bounded convergence. The same tail argument gives

$$
\sup_{s,a}\left|\frac{\Omega_{\kappa,n,\rm src}(a)}
{\Omega_{\kappa,n}(a)}-p_S\right|\longrightarrow0.
$$

This assertion uses the fixed, static position-only cap of earlier stages.
It neither evaluates nor proves finiteness of the original full-shell BV
functional. It also relies on the compact phase asymptotics of stage 8;
finite-parameter numerical certificates below do not independently establish
that analytic input.

## What is still missing for an explicit rate

The argument gives no bound on the growth of $\eta_R$'s constants as $R$
increases. Setting $R=R(b)$ and announcing an $O(b^\alpha)$ rate is therefore
unjustified. A quantitative theorem needs uniform coefficient-difference
bounds, second source-phase derivatives, and screen drift on growing
windows, followed by an explicit balance with $T(R)$. Finite tables at
three spins cannot supply those hypotheses. The original full-shell BV
and full-shell geometric midpoint functionals remain separate open tasks.

The standard separated Kerr geodesics are background material; see
[Gralla and Lupsasca, *Null geodesics of the Kerr exterior*](https://arxiv.org/abs/1910.12881).
No new-priority claim is made for the compactness or integration arguments.
