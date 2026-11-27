# Joint recentering of the model slope ratio

Keep the stage 27 critical family, radial endpoints, physical
width band and positive turning root. Write
$\xi=\log X$, $v=\log\delta$, $H=X+X^{-2}$, $S=p+H$,
$q=p/S$, $\tau=p/(p+X)$, $a=2+q-\tau$, $\beta=1+2q$,
and $C=2\beta-a\tau$. The width identity and model potentials
give $p_v=p/a$, $A=4pSa$, $B=4S\beta$,
$A_v=4Sp_v C$ and $B_v=12p_v$.

## Positive dimensionless moments

Set $u=\sqrt p\,\lambda$ after differentiating the original
integrals for $J$ and $\Psi$. Define

$$
D=a+\beta\lambda^2+q\lambda^4,\qquad
N=C+3q\lambda^2,\qquad s_\lambda=1+\tau\lambda^2,
$$

$$
L=\int_0^\infty\frac{N}{D^{3/2}}\,d\lambda,\qquad
F=\int_0^\infty\left\{
\frac{N}{D^{3/2}s_\lambda}
+\frac{2\tau}{D^{1/2}s_\lambda^2}
\right\}\,d\lambda.
$$

The same positive factor $p_v/(p\sqrt S)$ appears in both
slope integrals. Consequently the ratio is

$$
\mathscr R=\frac{\Psi_v}{J_v}
=\frac{2T_0}{X+p}\frac{F}{L}.
$$

All quantities are positive. Normalize before differentiating
this ratio, so variation from the common factor cancels.
With $h=H_\xi/H\in[-2,1]$ and
$\ell=p_\xi/p=((1-\tau)-(1-q)h)/a$, the derivative inputs are

$$
(q_v,\tau_v)=\frac{1}{a}(q(1-q),\tau(1-\tau)),
\qquad (q_\xi,\tau_\xi)=(q(1-q)(\ell-h),\tau(1-\tau)(\ell-1)).
$$

For $i=v,\xi$, the integrand log derivatives are
$N_i/N-3D_i/(2D)$ for $L$,
$N_i/N-3D_i/(2D)-(s_\lambda)_i/s_\lambda$
for the first contribution to $F$, and
$\tau_i/\tau-D_i/(2D)-2(s_\lambda)_i/s_\lambda$
for the second. The last quotient is used in the regular
form $(1-\tau)p_v/p$ or $(1-\tau)(\ell-1)$.
In every cell, also constrain $D_i/D$, $N_i/N$ and
$(s_\lambda)_i/s_\lambda$ to the convex hulls of their
coefficient log derivatives. This makes the enclosure regular
on the faces $q=0$ and $\tau=0$.
For $\xi$, the log derivative of the ratio is affine in $h$
after fixing $q,\tau$, because the positive measures are
independent of $h$. It suffices to evaluate its two endpoints.

The certificate covers $0\le q\le\tau\le1$ with 2080
outward boxes and integrates on 176 slabs up to $\lambda=64$.
Use $1\le a\le2$ and $C\ge1$ from
$(2+q-\tau)\tau\le1+q$. In the tail,
$D\ge\lambda^2(1+q\lambda^2)$,
$q\lambda^2/(1+q\lambda^2)^{3/2}\le1$, and
$\tau\lambda^2/(1+\tau\lambda^2)^2\le1/4$.
The positive integrands of $L,F$ are therefore bounded
by $9\lambda^{-3}$ and $9.5\lambda^{-3}$.
The derivative factors on those tails are bounded by
5 and 6 in $v$, and 26 and 30 in $\xi$.
For example $|a_i|\le0.25,2.25$ respectively,
$|C_i|\le1.75,9.25$, and $|D_i/D|\le1,5$.
The signed tail integrals are charged on both sides.
Bound the combined log derivative using the integrated
positive denominators and the explicit prefactor. This gives

$$
|\partial_v\log\mathscr R|<1.490,qquad
|\partial_\xi\log\mathscr R|<3.831.
$$

[Moment proof records](results/ratio_moments.json)

## Recentring and finite-source occupations

Let $d_v,d_\xi$ be the inherited event-root and label displacements.
The continuous path is covered by the same model inequalities.
With $D_r=M_vd_v+M_\xi d_\xi$, the model slope ratio is changed
by at most $e^{D_r}-1$. If $\eta_\Phi$ and $\eta_E$ are the
same-point bounds from stage 27, the ratio of the exact speed to the
frozen model speed has relative error at most

$$
\eta=e^{D_r}-1
+e^{D_r}\frac{\eta_\Phi+\eta_E}{1-\eta_E}
+\eta_{\mathrm{polar}}.
$$

Here the polar endpoint is the explicit $t$ derivative and
$\eta_E$ is the local clock error before recentering. The density
comparison still uses its own recentered clock and width errors.

The inherited periodic primitive bounds the weighted cap integral
with error $P=16/\omega$ for the frozen positive speed $\omega$.
Let $q_+=p_{0.4,\mathrm{up}}+\varepsilon_{\mathrm{edge}}$ be the
upper possible average occupation. The true occupation is at most
$((1+\eta)q_++P)/(1-\eta)$. The stage 28 comparison uses that
upper in the density fee and retains the two exact factors
$2\eta q_+/(1-\eta)$ and $P/(1-\eta)$ in the speed
and primitive fees. It also saves a threshold table with the
earlier occupation bounds and only the joint ratio changed.

With the inherited radius-10 tail certificate, test the same
core inclusion and phase guards at the start of each affine
window. Each new factor in the occupation fee is positive and
nonincreasing with increasing log spin. The normalized error
monomials still satisfy $p/(q-1/2)<10$ in $R^p b^q$. The exact
window endpoints thus extend continuously. The search certifies
its displayed finite grid of starting windows.
[Window and fee records](results/joint_window.json)
