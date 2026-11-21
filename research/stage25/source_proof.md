# An effective error bound for the fixed circular cap

The benchmark-independent statement uses the critical family of stage 24:
$b=\kappa^{1/3}$, $i=i_*+b^2\nu$, $|\nu|\le1$ and integer orders with
$1\le s=nb\le6$. The radii, shell and band are those of stage 24.
The source is the static equatorial cap of radius $c=0.4$ at any fixed
azimuth. Write $p_c$ for its certified limiting polar occupation factor.
The argument below bounds the actual source area $A_{\rm cap}$ via

$$
\left|\frac{A_{\rm cap}}{b^6p_c C(s,\nu)}-1\right|
\le A\kappa^{1/6},\qquad 0<\kappa\le\kappa_0.
$$

The certified pairs $(A,\kappa_0)$ and upper errors at the printed thresholds are:

| $A$ | Conservative $\kappa_0$ | Relative upper at threshold |
|---:|---:|---:|
| 18090543 | $2.7845449412\times10^{-48}$ | 21.458% |
| 10782928 | $6.2131595868\times10^{-49}$ | 9.961% |
| 1738371 | $6.9021968341\times10^{-51}$ | 0.759% |

This internal bound is deliberately conservative. Its threshold is
specific to the source proof and is much smaller than the geometric
threshold. The estimate concerns area integrated over the entire order
phase and makes no claim about a source-weighted isolated midpoint.
External review remains deferred.

## 1. The complete radial phase through one width derivative

Use the core chart of stage 24. Put $v=\log\delta$, $\delta=w/b^4$,
$P=\rho/b^2$, $U=X+P+u^2$, and let $p$ be the model turning root at
the same $X,\delta$. Write $U_0=X+p+u^2$. The exact combined radial
kernel, including both horizon poles, is

$$
H_b=\frac{2}{U}\,
\frac{a[1-(b^2 L+b^4)/(2U)]}{1-b^2/U^2},\qquad
L=-X^2+2/X+\delta\sqrt{1+b^2X}(1-b^2X/2).
$$

Indeed $a\ell=2+b^4L+b^6$ and the scaled horizon denominator is
$U^2-b^2$. The finite normalized phase is
$2\sum_{j=1}^2\int_0^{V_j/b}H_b Q_b^{-1/2}\,du$, with
$Q_b=Q_b^{(4)}+b^2u^6$, whereas
$\Psi=4\int_0^\infty (2/U_0)Q_0^{-1/2}\,du$. Here $Q_b^{(4)}$
is the quartic after the outer turning point is removed, and $V_j$
are the unscaled endpoint distances used in the time proof.

We give the bounds at the exact $X,\delta$, with the exact derivative
at fixed physical fold label and the model derivative at fixed $X$.
Let $e=b^2R^2$, $g=b^2R^5\le10^{-6}$. The core satisfies
$1/R\le X\le R^2$, $\delta\le1395$, $S=\rho+h\le3e$.
The stage 18 root comparison gives $|\log(P/p)|\le32S$, so
$|P/p-1|\le64S$. Its first-root estimates give a fixed-$X$
difference between exact and model logarithmic width slopes of at
most $80S$, using $|q-q_0|,|t_0-t_{0,\rm model}|\le8S$.
The normalized label root derivative in stage 21 has
$|\partial_{\log x}\log\rho|\le8$ here. To see the last bound from
`root_label`, use $|L_u|<3$, $|K_u|<2$, $|J_u|<1$,
$a>1-32S$, $e_{\rm root}<1+16S$ and $S\le2^{-20}$.
The stage 19 drift gives $|\partial_v\log X|\le 1000b^2$.
Together these imply

$$
|U/U_0-1|\le1000e,\quad
|U_v-p_v|/U_0\le1000e,\quad |U_v/U|\le3.
$$

For the second estimate, the fixed-$X$ difference costs at most
$208Sp$ and the drift of $P$ costs at most $8000b^2P$. The label
term costs at most $1000b^2X$, with $R\ge32$.
Substitution in $L$, using $\delta\le1395$ and $\delta_v=\delta$,
gives $|L|\le4R^4$, $|L_v|\le20R^4$.
The bracket multiplying $2/U$ differs from one by at most $100g$,
and its width derivative has the same bound. For example, the
numerator perturbation is at most $3g$, its derivative at most $20g$,
and the denominator is at least $1-g$ with derivative at most $6g$.
Using the above relative bounds for $U$ and $U_v$ gives

$$
|H_b-H_0|+|(H_b)_v-(H_0)_v|\le 10^5g H_0,
\qquad H_0=2/U_0.
$$

In particular $0<H_b\le4H_0$ and $|(H_b)_v|\le10H_0$.
The zeroth and first pointwise coefficient-interpolation estimates
of stage 22 give $|\partial_v^j[(Q_b^{(4)})^{-1/2}-Q_0^{-1/2}]|
\le10^4(3e)Q_0^{-1/2}$, $j=0,1$. Their certified multipliers
refer to the pointwise interpolation before integration. Also
$|Q_{b,v}^{(4)}|\le100 Q_b^{(4)}$ and $|Q_{0,v}|\le2 Q_0$.
Multiply the two comparisons and integrate, using
$H_0\le2R$ and $4\int_0^\infty Q_0^{-1/2}=T_0J_0$ with
$J_0\le12$ and $T_0<2$.

The sextic term has a better bound here than in the time integral.
Since $Q_b^{(4)}\ge4u^4$, its kernel gap is at most $b^2/16$.
Its first derivative is at most 150 times that gap, by differentiating
the positive interpolation in the sextic coefficient. With the
weight $H_0$ its integral is finite, since
$\int_0^\infty H_0\,du\le\pi\sqrt R$. For the two model tails,
$H_0Q_0^{-1/2}\le u^{-4}$ and the absolute first derivative is at
most twice this bound. The lower limit is $V_j/b\ge 2/b$.
The moving endpoint terms are bounded using $|V_{j,v}|\le1$,
which follows from the bounds on $X_v,P_v$ and $V_j\ge2$.
They are at most $16b^3$ in total, including the two tail terms.
The combined estimates give, for each $j=0,1$,

$$
|\partial_v^j(b^3\Phi_r)-\partial_v^j\Psi|
\le 10^{10} b^2R^6 .
$$

## 2. Recenter the slope and compose with the event

On the enlarged model label interval $1/(2R)\le X\le2R^2$,
the positive moment on $[\sqrt p,2\sqrt p]$ gives
$-\Psi_v\ge m_\Phi/R^3$ with
$m_\Phi=8/[124^{3/2}(2+5U_0^*)\sqrt5]$, where $U_0^*$ is the
archived model-root upper on the extended clock levels. The derivative
of the integrand is a positive sum proportional to
$p_v U_0^{-2}Q_0^{-1/2}$ and $Q_{0,v} U_0^{-1}Q_0^{-3/2}$.
The logarithmic derivatives of this sum in $\log X$ and $v$
are bounded in absolute value by 32. In detail
$|p_{v,u}/p_v|\le21/4$, $|p_{vv}/p_v|\le5/4$,
$|U_{0,u}|/U_0\le3$, $|U_{0,v}|/U_0\le1$,
$|Q_{0,u}|/Q_0\le6$, $|Q_{0,v}|/Q_0\le2$,
$|Q_{0,uv}|/Q_{0,v}\le45/4$ and $|Q_{0,vv}|/Q_{0,v}\le9/4$.
The positive-term derivations of these bounds are in the
[relative clock note](geometric_proof.md).
The displacement to $(X_0,\delta_s)$ is bounded by
$2R^4b^2+L_1Rb+L_2R^5b^2$. For the tested guard where the log
variation is below $1/2$, conversion to relative slope error costs
at most twice the log variation.

For the angular phase, use the complete and incomplete third-kind
integrals in the exact BV kernel. A series calculation on the full
angular cube gives orbital gradients below 100 for $u_+,m$,
$\ell/\sqrt W$ and the observer complementary-amplitude factor.
The $(x,z,w/h)$ width derivative has absolute-component sum at most
$10e$ since $w/h\le 2e$ and $|\partial_v\log X|<1$. Thus
each orbital derivative above is at most $1000e$.
At fixed orbital constants the physical phase amplitude $\alpha$
satisfies $F(\alpha\mid m)=K(m)(2t-1)$.
On $u_+\in[0.4,0.6]$, $m\in[-0.2,0]$, $|\alpha|\le\pi/2$,
the Legendre integrands and their first state derivatives are
bounded by 100. This follows directly from $1-u_+\sin^2\alpha\ge0.4$,
$1-m\sin^2\alpha\ge1$. Also
$|\alpha_v|\le10|E_v|+10^4e$, by differentiating the implicit amplitude
with $F_\alpha\ge1/\sqrt{1.2}$ and $t_v=E_v$.
For the initial term, use the complementary sine $bZ H$, with
$bZ\le2bR$, $|H|<2$. The complementary characteristic is
$-u_+/(1-u_+)$ and parameter $-m/(1-m)$, both regular for
$|bZH|<0.01$. The prefactor $[(1-u_+)\sqrt{1-m}]^{-1}$ and its
orbital derivatives are bounded by 100. These interval bounds give
the conservative angular derivative upper
$10^9e(n+1)+10^6|E_v|$, including the complete-period term.
With $nb\le6$ and $|bE_v|\le15$, its scaled contribution is
at most $10^{10}b^2R^2$. The radial and angular comparison therefore
costs at most $2\cdot10^{10}b^2R^6$ before recentering.

At fixed $Z$ freeze the reference phase speed
$\omega=b^{-2}\Psi_v(X_0,\delta_s)/J_{0,v}(X_0,\delta_s)>0$.
Let $\eta_E$ bound the relative clock error and $\eta_\Phi$ the
relative error of $b^3\Phi_v$ versus the recentered model slope.
The exact event derivative is

$$
\frac{\Phi_t}{\omega}
=\frac{b^3\Phi_v/\Psi_v(X_0,\delta_s)}
       {bE_v/J_{0,v}(X_0,\delta_s)} .
$$

The tested guards give $\eta_E,\eta_\Phi<1/4$ and bound
$|\Phi_t/\omega-1|$ by $2(\eta_E+\eta_\Phi)$.
This composition requires one width derivative of the full radial
azimuth. Freezing the positive model speed allows the subsequent
substitution without differentiating the inverse exact speed.

## 3. Polar edge and periodic cancellation

For fixed $t$, the exact orbit differs from its limiting state by
at most $600e$ in $u_+$ and $m$. Implicit differentiation of the
same real amplitude in $m$ gives
$|\cos\theta-\cos\theta_0|\le6000e$, allowing the equatorial reflection
that leaves the cap invariant. The map from this polar cosine to
the half-width is
$\beta(z)=\arctan(\sqrt{(\sin^2 c-z^2)_+}/\cos c)$.
The square-root inequality gives
$|\beta_\kappa-\beta_0|\le10^4 Rb$, including the cap edge.
Upper and lower clipped translates of $\beta_0$ by this error
sandwich the cap indicator, and are unimodal with variation at
most $2c$.

For a clipped profile $\beta_\pm$ take the periodic primitive
$P(\phi,\beta)=\int_0^\phi(\mathbf1_{|u|_{2\pi}\le\beta}-\beta/\pi)du$,
with a fixed period origin. It has sup norm at most $2c$ and is
4-Lipschitz in $\beta$. Partition the phase interval and use the infimum and supremum of
the clipped profile on each partition cell as constant profiles.
For each constant profile integrate its exact periodic primitive
by substituting the monotone azimuth. Endpoint terms telescope
with errors bounded by the variation of the sequence of cell
extrema times the Lipschitz constant. Both sequences are unimodal
and have variation at most $2c$. On refinement the step-profile
averages converge uniformly to the continuous profile, so these
two comparisons bound the weighted mean-zero integral with
weight $\Phi_t/\omega$ by $16/\omega$. Replacing that weight by one adds at most
$\sup|\Phi_t/\omega-1|$ since the mean-zero integrand is bounded by
one. The endpoint primitive terms are included. The bound is
independent of the initial azimuth. With $-J_{0,v}\le12$ the
primitive fee is at most $192b^2R^3/m_\Phi$.

The true density can now be replaced by the model density with
an error at most its relative density bound times model mass.
Integrate the clipped comparison and the error at each label and
sign. The physical core is a fixed label interval for all phases,
so its endpoint has zero label measure. All unrepresented physical
sheets and the cutoff boundary are charged to the positive area
tail. The omitted model cap is bounded by its model geometric
tail. The sum of both charges is bounded by the stage 24
area-plus-midpoint tail budget. Division by $p_c C$ uses the
certified lower for $p_c$ and the original geometric coefficient
lower for the tail. The stage 19 inverse-phase obstruction is
compatible with this proof, which applies the substitution only
on the core.

## 4. Numeric assembly

The replay tests affine windows with $y=\log(1/b)\ge y_0$,
$R=(8/5)r$, and $r(y)=r_0+(y-y_0)/c_{\rm tail}$. The initial core and tail
inclusion inequalities are strict and improve as $r$ grows.
Every guard or error monomial decreases after multiplication
by $e^{y/2}$ whenever its power ratio satisfies
$c_{\rm tail}r(60)>p/(q-1/2)$ for $R^p b^q$. The largest
ratio used is 18, and the initial tail argument exceeds 52.
For an error $e^L-1$, use the initial secant slope of the exponential
times $L$ and apply the same reasoning. The absorbed tail polynomial
decreases since its degree is five and $c_{\rm tail}r(60)>10$.
The inherited fixed-far relative amplitude $4\times10^{-101}$ is
charged separately at the same power. The interval replay verifies
the coefficient comparisons, original
entry guards and assembled amplitude at the initial window.
[Source assembly certificate](results/source_window.json)
