# The finite-cap leading coefficient for a full single integer order

This is an internal qualitative asymptotic proof for the repository's
static equatorial cap of angular radius0.4, not an explicit full-shell
finite-parameter source error rate. External review is deferred in this
round. The source indicator is retained in the physical calculation.

## Statement

Keep the physical shell, radii10 and30, band $0<w\le0.01$ and common
reference convention of stage23. Let $b=\kappa^{1/3}$,
$i=i_*+b^2\nu$, $|\nu|\le1$, and let integer $n$ satisfy
$s=nb\in[1,6]$. Denote the complete single-order cap area by
$A_{\kappa,\mathrm{cap}}$. Then

$$
\frac{A_{\kappa,\mathrm{cap}}}{\kappa^2}
=C_{\mathrm{cap}}(s,\nu)+o(1),\qquad
C_{\mathrm{cap}}(s,\nu)=p_{0.4}C(s,\nu),
$$

uniformly on this critical family. The limit factor is

$$
p_c=\int_0^1\frac{\beta_0(t)}{\pi}\,dt>0,
$$

where $\beta_0$ is the azimuth half-width of the cap along the limiting
polar orbit $(a,\ell,q)=(1,2,3)$. A continuous interval quadrature of
$p_c$ and the inherited positive geometric lower bound give a strictly
positive explicit lower for $C_{\mathrm{cap}}$.

There is no claimed leading formula here for a source-weighted isolated
midpoint trace, and no numerical uniform exponent/amplitude/threshold
for the source error. Those are separate from the geometric theorem.

## 1. Why the earlier two-phase band result is insufficient by itself

The stage7 weak limit is proved on a positive scaled-duration band.
A single integer order has a shrinking scaled-duration width, so that
theorem cannot simply be restricted to one order. An exact duration
level can even miss the cap completely. The present argument instead
uses the complete phase $0\le t\le1$ inside the moving order.

Stage23 supplies the missing compact root existence/count correspondence:
on each fixed common-label core there is one near root for each sign
and every phase. Its density obeys
$\kappa^{-2}\rho_{\kappa,\sigma}\to a_0(Z,s,\nu)$ uniformly, with a
limit independent of $t$. The nonnegative geometric tail controls
discarded physical branches for every bounded source weight.
The precise inputs are the [stage 23 support/density proof](../stage23/closure_proof.md),
the [stage 7 compact radial phase expansion](../stage7/有限源的双相位弱极限.md),
and the original cap-variation formula in
[the stage 11 BV kernel](../stage11/bv_kernel.py).

## 2. The fast azimuth on a compact order core

Fix a compact $Z$ core and compact $s,\nu$ ranges. The model label
$X_0$ and width $\delta_s$ range over positive compact sets. Write
$v=\log\delta$. The exact combined radial azimuth kernel is
$a(2r-a\ell)/\Delta_r$, the same kernel used in the finite BV code.
The stage7 turning-point change of variables gives the compact expansion

$$
\kappa\Phi_r=\Psi_0(X,\delta)+O(b^2)
$$

in the required parameter derivatives. This is a local compact
statement; its constant is not asserted to be a certified polynomial
over a growing window.

For clarity, the leading phase and its strict derivative signs can be
checked without the elliptic representation. Put $H=X+X^{-2}$ and let
$p>0$ solve $\delta=p^2(p+H)/(p+X)$. Define

$$
A=8p^2+4(H+X)p+\frac{4(H-X)Xp}{p+X},\qquad B=12p+4H.
$$

Then the same two-leg convention gives

$$
J_0=\frac4{T_0}\int_0^\infty\frac{du}{\sqrt{A+Bu^2+4u^4}},\qquad
\Psi_0=8\int_0^\infty\frac{du}{(X+p+u^2)\sqrt{A+Bu^2+4u^4}}.
$$

Here $dp/d\delta>0$, $A_p>0$ and $B_p=12>0$; every differentiated
denominator increases with $p$. Hence both $J_{0,v}$ and
$\Psi_{0,v}$ are strictly negative. Their ratio and its needed
derivatives are continuous on the positive compact root range. The
independent integrals in source_speed.py use exactly these formulas.

The angular part has the form $nA(\mathrm{orbital\ parameters})+
H(\mathrm{orbital\ parameters},t,\mathrm{observer\ phase})$.
Complete and incomplete third-kind elliptic integrals are smooth here:
$u_+<1$, $m<0$, and the polar orbit stays away from the axis.
The observer initial term is regular at $Z=0$ after its argument is
written as $bZ$ times a smooth factor, as in the exact fold BV formula.
Although $n=O(b^{-1})$, angular contributions to $\kappa\Phi_v$ are
$O(b^2)$: the explicit $t$ derivative is multiplied by
$t_v=E_v=O(b^{-1})$. For second derivatives the angular contribution
can be $O(b)$, which is sufficient below; it must not incorrectly be
reported as an $O(b^2)$ bound at every derivative order.

The event comparison gives $bE_v=J_{0,v}+O(b)$, while the critical
radial-label drift is $O(b^2)$. Consequently, along the event root,

$$
b^2\Phi_t=\frac{\kappa\Phi_v}{bE_v}
=\frac{\Psi_{0,v}}{J_{0,v}}+O(b).
$$

Both model derivatives are strictly negative. Their ratio has a
positive lower on every compact core; the explicit stage18 positive
phase moment is one available lower. Thus $\Phi_t>0$ on each fixed
core for sufficiently small $\kappa$, uniformly in phase and the
critical family. Differentiating along the event gives
$b^2\Phi_{tt}=O(b)$ on the compact core.
Indeed $v_t=1/E_v=O(b)$ and the recentered label satisfies
$X_v=O(b^2)$, hence $X_t=O(b^3)$. The $t$ derivatives of both
$\kappa\Phi_v$ and $bE_v$ are $O(b)$ on that core. Differentiating
their quotient proves the asserted scaled second-derivative bound.

This does not extend the positive-speed formula across the entire
finite shell. The discarded part is charged by positive geometric
mass. In particular, known finite source-azimuth stationary points
are not denied or assigned an inverse-speed bound.

## 3. Single-order azimuth selection

The polar cap half-width $\beta_\kappa(t)$ converges uniformly to
$\beta_0(t)$. Its support remains in a fixed interior phase interval.
Equatorial symmetry makes a possible north/south parity reflection of
the polar orbit irrelevant to this particular cap profile.
Near that support the limiting cosine of latitude has a strictly
positive phase derivative, so the rising/falling cap profile persists.
The square-root cap edges cause no jump in $\beta$; their total
variation is bounded.

Let $B_\kappa=\rho_\kappa/\Phi_t$. On the compact core,
$B_\kappa=O(\kappa^2b^2)$ and
$\partial_tB_\kappa=O(\kappa^2b^3)$, using the compact root/density
derivative bounds and the preceding phase estimates. Apply the
original signed-variation cap formula on this positive-speed core:
the difference between the true cap integral and its azimuth average
is $O_K(\kappa^2b^2)$. Equivalently one may integrate the bounded
zero-mean periodic primitive of the cap indicator along $\Phi$.
The bound is independent of the initial azimuth, which may oscillate
with $\kappa$ and the integer order.

It follows that, on the fixed core,

$$
\kappa^{-2}A_{\kappa,\mathrm{cap},K}
\longrightarrow
2\int_K a_0(Z,s,\nu)\,dZ
\int_0^1\frac{\beta_0(t)}{\pi}\,dt.
$$

No random initial phase or time average of an emitting object has
been introduced. We average a deterministic rapidly varying azimuth
inside the complete order phase.

## 4. Restoring the complete shell

The cap indicator and its azimuth average lie in $[0,1]$. The uniform
physical geometric tail from stages21–24 therefore bounds both omitted
source masses. The same model coefficient tail controls the missing
leading mass. First take $\kappa\to0$ on a fixed core, then enlarge
the core. The tails tend to zero uniformly in $s,\nu$ and the positive
geometric coefficient has a uniform lower. This proves the full-shell
qualitative limit and the source leading factor stated above.

This two-limit argument does not provide an explicit global source
power rate. That would require quantitative growing-window control
of $\kappa\Phi_v-\Psi_{0,v}$, its necessary derivatives, finite polar
selection error and every boundary charge. The improved **geometric**
power-rate table does not supply those missing source constants.

## 5. A regular positive formula for the cap factor

Set $z=\cos\theta$, $c=0.4$. In the limiting orbit,
$dt=dz/[T_0\sqrt{3-6z^2-z^4}]$ and
$\tan\beta=\sqrt{\sin^2c-z^2}/\cos c$.
The substitution $z=\sin c\sin u$ removes the cap-edge square root:

$$
p_c=\frac{2\sin c}{\pi T_0}\int_0^{\pi/2}
\frac{\cos u\,\arctan(\tan c\cos u)}
{\sqrt{3-6\sin^2c\sin^2u-\sin^4c\sin^4u}}\,du.
$$

All factors are positive in the interior and smooth at the endpoints.
The certificate uses midpoint values and complete interval second
derivatives. Multiplication by the geometric $C_{\min}$ gives the
source coefficient lower. This agrees with the earlier broad-band
factor, but its applicability to a single order follows from the
new compact phase argument, not from restricting that earlier theorem.
