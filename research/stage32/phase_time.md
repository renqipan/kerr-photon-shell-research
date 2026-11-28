# Polar order, azimuth, and coordinate time in the critical family

Use dimensionless Kerr quantities with $G=c=1$, scaling radii and elapsed Boyer–Lindquist time by $M$. The dimensionless spin is $a=\sqrt{1-\kappa^2}$ and $b=\kappa^{1/3}$. Orient the two radial legs from launch to return in the positive Mino parameter, with unwrapped azimuth and positive elapsed time. The source and observer radii are $10M$ and $30M$. The physical shell is the spherical arc $q_c\ge0$ with the [reference normal displacement](../stage30/normal_form.md#2-width-actual-turn-and-compact-event-inverse) $0<w\le0.01$, exterior returning turn and observer visibility. Condition on exactly $n$ half-open polar turns, with $s=nb\in[1,6]$ and $i=i_*+b^2\nu$, $|\nu|\le1$. The compact computations below also apply before event selection, at fixed positive compact radial labels $X=(r_c-1)/b^2$ and widths $\delta=w/b^4$. Use $\eta\in[0,1]$ for the phase within an integer order.

## Separated equations and the radial phase

With $z=\cos\theta$, $P=r^2+a^2-a\ell$, $\Delta=(r-1)^2-\kappa^2$ and $D=q+(\ell-a)^2$, the dimensionless Mino equations are

$$
\begin{aligned}
(dr/d\lambda)^2&=\mathcal R=P^2-\Delta D,&
(dz/d\lambda)^2&=q-(q+\ell^2-a^2)z^2-a^2z^4,\\
d\phi/d\lambda&=aP/\Delta+\ell/(1-z^2)-a,&
d(t/M)/d\lambda&=(r^2+a^2)P/\Delta+a\ell-a^2(1-z^2).
\end{aligned}
$$

The radial integral convention sums the two integrals from $r_t$ to the fixed radii. Absorbing $-a$ into the azimuth radial kernel gives $\Phi_r=\int a(2r-a\ell)\,d\lambda/\Delta$, the Stage 24 convention. Let $\Lambda$ be the total Mino lapse, $T$ the actual polar half-period, and $T_*=T(1,2,3)$. The floor convention gives $|n-\Lambda/T|\le1$, including the one-sided convention at the fold. The reference impacts satisfy

$$
\ell=2+b^4(-X^2+2/X+\delta)+O(b^6),\qquad
q=3+b^2(8X-4/X^2)+O(b^4).
$$

Write $Y=(r-1)/b^2$, $H=X+X^{-2}$, and let $p>0$ solve $\delta=p^2(p+H)/(p+X)$. With $Y=Y_b+u^2$, the exterior turning point is at $Y_b=X+p+O(b^2)$ and each leg has $b\,d\lambda=2\,du/\sqrt{Q_b}$. Here $Q_b=A_b+B_bu^2+4r_tu^4+b^2u^6$ and $Q_b\to Q_0=A+Bu^2+4u^4$, with $A=4(3p^2+2Hp-\delta)>0$ and $B=12p+4H$. The expansion coefficients and their parameter derivatives follow from the [exact normal form](../stage30/normal_form.md#2-width-actual-turn-and-compact-event-inverse). Define

$$
J_0=\frac{4}{T_*}\int_0^\infty\frac{du}{\sqrt{Q_0}},
\qquad
\Psi_0=8\int_0^\infty\frac{du}{(X+p+u^2)\sqrt{Q_0}} .
$$

Indeed, $b^2aP/\Delta=2/Y+O(b^2)$ over the full scaled leg $Y_b\le Y\le (R_j-1)/b^2$, with $Y_b$ bounded away from zero on each fixed compact core. This follows from the exact identity $P=b^2(2Y+b^2Y^2)+a^2+1-a\ell$ and $a^2+1-a\ell=O(b^4)$. Subtracting the bounded $a$ term leaves the same leading kernel. The perturbation of $1/\sqrt{Q_b}$ against $1/Y$ has an integrable $O(b^2)$ majorant, since $(1+u^6)/(1+u^4)^{3/2}(1+u^2)^{-1}$ is integrable. The kernel error integrates against $O((1+u^2)^{-1})$. The omitted leading tail is $O(b^3)$ because the integrand in $\Psi_0$ is $O(u^{-4})$ at the fixed endpoints' scaled cutoffs. Replacing $Y_b$ by $X+p$ adds $O(b^2)$. Differentiating the same fixed-turn kernels gives the compact $O(b^2)$ bound with up to two $X,\log\delta$ derivatives for the radial phase. The endpoint derivatives are smaller than $O(b^2)$, since the upper limit is $O(b^{-1})$ with parameter derivatives $O(b)$. For the clock the sextic perturbation and omitted tail instead give $b\Lambda=T_*J_0+O(b)$. Thus

$$
bn_\theta=J_0+O(b),\qquad
\kappa\Delta\phi=\Psi_0+O(b^2)
$$

at fixed $(X,\delta)$. The polar addition to $\kappa\Phi_r$ is $O(b^2)$ because the true polar orbit tends to $(a,\ell,q)=(1,2,3)$, with bounded $\csc^2\theta$, and $\Lambda=O(b^{-1})$. On a fixed fold core with the model event width $\delta_s$, substitution of the exact event root gives in general an $O(b)$ value error relative to $\Psi_0(X_0,\delta_s)$, because $b\Lambda$ and the finite event phase shift the width at order $b$. This distinction matters numerically. [Stage 24 phase and speed](../stage24/source_limit.md#2-the-fast-azimuth-on-a-compact-order-core)

## First term in the co-rotating lapse

Subtract the azimuth integrand before evaluating the time difference. Its exact radial and angular parts in the separated convention above are

$$
\frac{(r^2+a^2-2a)P}{\Delta},
\qquad a\ell-a^2(1-z^2)-2\ell/(1-z^2)+2a .
$$

For $Y$ on the scaled leg the radial part is $4+O(b^2(1+Y))$. Use $r^2+a^2-2a=(r-1)(r+1)+(1-a)^2$ and the expression for $P$ above. Its error integrated with $d\lambda$ is $O(1)$ at fixed finite endpoints, since $Y=O(1+u^2)$ and the upper $u$ is $O(1/b)$. Thus the radial part contributes $4\Lambda+O(1)$. The remaining angular function is periodic in the actual half-period, is even in $z$, and contributes the period mean times $\Lambda$ plus a bounded incomplete-period part. Its period mean varies by $O(b^2)$ because the true impacts converge smoothly and the limiting turn is simple and away from the poles. Set $V_*=2\sqrt3-3$, $W_*=3+2\sqrt3$, and define the gap per half-period by

$$
\mathcal H_*=\int_{-\pi/2}^{\pi/2}
\frac{7+V_*\sin^2\chi-4/(1-V_*\sin^2\chi)}
{\sqrt{W_*+V_*\sin^2\chi}}\,d\chi
=2.16217949143315\ldots .
$$

The numerator is strictly positive for $0\le z^2<V_*$ and vanishes at $z^2=V_*$. It decreases strictly in $z^2$. Hence the first surviving coefficient is positive. The two asymptotic formulas on a compact core are

$$
\kappa\Delta t/M=2\Psi_0+O(b^2),\qquad
\Delta t/M-2\Delta\phi=\frac{\mathcal H_* J_0(X,\delta)}{b}+O(1).
$$

At exact order the second formula is $\Delta t/M-2\Delta\phi=n\mathcal H_*+O(1)$ since $\Lambda/T=n+O(1)$ and $T=T_*+O(b^2)$. The $O(1)$ term can depend on both endpoint radii and on the ray. The leading cancellation therefore leaves a divergence of order $\kappa^{-1/3}$ in this transition regime. The bounded remainder assertion is local on a fixed core.

## Physical complement and global control

The [Stage 21 visibility inequality](../stage21/quantitative_progress.md) excludes $x=r_c-1\le b^2/R$ for $R\ge3$. For each fixed large $R$ the [Stage 23 support theorem](../stage23/closure_proof.md#2-full-phase-existence-exactly-one-near-root-per-sign) supplies exactly one near root for each sign and each $\eta$ on the common fold core, and [Stage 24](../stage24/threshold_proof.md#1-the-radius64-restriction-and-the-rate-loss) bounds the rest of the physical area divided by $b^6$ by a polynomial times $e^{-cR/4}$ plus a far contribution tending to zero as $b\to0$. The model has the same tail bound. The two-limit argument uses every physical branch, both radial legs and the full phase range. It makes no assumption on azimuth speed off the core.

The relevant scaled observables also admit uniform bounds on this entire shell for small $b$. The physical exterior returning root is on the positive displacement branch $r_t>r_c$ of the [exact quartic](../stage9/有限参数外包、覆盖预算与物理验证.md). In the near region $x$ small the reference band increases $\ell$, so $P(r)\le P_c+r^2-r_c^2\le C(r-1)$, where $P_c$ is the spherical value. Moreover $P>0$ along the returning outer leg since it is positive at the endpoints and cannot vanish where $\mathcal R\ge0$ and $\Delta D>0$. With the visibility lower bound, $(r-1)^2-\kappa^2$ is comparable to $(r-1)^2$ uniformly. Therefore the radial phase and time kernels are bounded by $C/b^2$ and the radial difference kernel by $C$. In the far region all these kernels are uniformly bounded by the positive lower radius gap and bounded impacts.

For the angular terms write $(dz/d\lambda)^2=(V-z^2)(W+a^2z^2)$ with $V\in[0,1]$, $W=-a^2u_->0$. The physical impacts form a bounded set with $W$ bounded below at sufficiently small spin deficit. A zero of $W$ in its closure would require $q=0$, $\ell^2\le a^2$. Since $q/q_c$ is bounded away from zero, $q_c\to0$ can occur only at the two equatorial endpoints in the extremal limit. There $\ell_c$ tends to $2$ or $-7$ and the allowed width keeps $|\ell|>1$. In the near endpoint this follows directly from $x\to0$ and the width sign, and in the far endpoint from $x\to3$. The same bounded impact set gives an upper bound on $T$. For $\ell\ne0$, $(1-V)(W+a^2)=\ell^2$ cancels the possible axial singularity after half-period integration:

$$
\int_{\rm half}\frac{|\ell|}{1-z^2}\,d\lambda
\le \frac{\pi|\ell|}{\sqrt W\sqrt{1-V}}
=\pi\sqrt{1+a^2/W}.
$$

A partial period satisfies the same bound by positivity. Rays with exactly axial crossing can be assigned values by a one-sided convention on a zero solid-angle slice. Combining these bounds and $\Lambda\le(n+1)T$ gives $|\kappa\Delta\phi|+\kappa|\Delta t|/M+b|\Delta t/M-2\Delta\phi|\le C$ on the full selected shell. These uniform bounds also allow polynomial moments of the scaled variables to pass to the weak limit. The geometric tail by itself controls bounded test functions and cannot be used for arbitrary unbounded weights.

## Conditional screen pushforward

At exact order let $G_{\kappa,n}$ be its geometric solid angle. For finite $\kappa$, the pushforward is obtained by integrating the two observables over every physical event root with its positive geometric Jacobian. In particular on the fold this is the geometric density $\rho_{\kappa,\sigma}(Z,\eta)\,dZ\,d\eta$ from [Stage 30](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers), with root summation and physical support. Set

$$
g(X)=8X-4/X^2,\quad g(X_0)+c_i\nu=Z^2,\quad
J_0(X_0,\delta_s)=s,\quad
h(Z)=\Psi_0(X_0,\delta_s)/(2\pi),\quad
a_0=\frac{2S_*\delta_s}{-J_{0,\log\delta}} .
$$

Then the conditional probability for any bounded continuous test $F$ of winding and time obeys

$$
\frac{1}{G_{\kappa,n}}\int_{\Omega_{\kappa,n}}
F\!\left(\frac{\kappa\Delta\phi}{2\pi},\frac{\kappa\Delta t}{M}\right)d\Omega
=\frac{2}{C(s,\nu)}\int_0^\infty a_0(Z,s,\nu)F(h(Z),4\pi h(Z))\,dZ+o(1),
\qquad C=2\int_0^\infty a_0\,dZ .
$$

Compact convergence follows from the local event inverse, the two equal leading sign densities and the compact integrals above. The tails and positive uniform lower for $C$ give uniform convergence over the declared family for each test. Including a third argument $b(\Delta t/M-2\Delta\phi)$ puts it at $\mathcal H_* s$ in the limit. The conditional means and moments have the same representation. The winding marginal can be evaluated directly by integrating over $\{h(Z)\le u\}$ to obtain its CDF. Equivalently, at regular values its density is $(2/C)\sum_{h(Z)=u}a_0(Z)/|h'(Z)|$. Indeed $h$ is positive and real analytic in the interior, and $h\le s T_*/(\pi X_0)\to0$ as $Z\toinfty$, so it is nonconstant and its critical labels form a null set. The integral representation covers critical values and the fold. The joint limit is carried by the line $v=4\pi u$. At finite spin even the unconditioned image of the smooth two-dimensional screen in three observables has zero three-dimensional Lebesgue measure. The order-conditioned finite-spin pair also has the direct integral representation above, independently of its local rank.

## Equatorial returns in the same conventions

For the prograde equatorial comparison use $q=0$, $\ell=2+\kappa B$, $r=1+\kappa y$ and fixed $B>\sqrt3$. The equatorial radial polynomial is $3y^2-4By+B^2+1$. Its outer root is $y_t=(2B+\sqrt{B^2-3})/3$. The two-leg azimuth limit is

$$
\kappa\Delta\phi_{\rm eq}\longrightarrow
2\int_{y_t}^{\infty}\frac{2y-B}{(y^2-1)\sqrt{3y^2-4By+B^2+1}}\,dy
=\log\frac{B+\sqrt3}{B-\sqrt3}.
$$

For example, $y=2B/3+(\sqrt{B^2-3}/3)\cosh u$ reduces the partial fractions at $y=\pm1$ to elementary integrals. The fixed finite endpoints have the same leading limit. An additive bounded angular offset in the definition of integer winding disappears after multiplication by $\kappa$. With the positive equatorial offset $\chi_{\rm eq}=(\ell-\ell_{c,\rm eq})/\kappa=B-\sqrt3+o(1)$, inversion gives $\chi_{\rm eq}\to2\sqrt3/(\exp(2\pi\kappa n_\phi)-1)$ at fixed positive scaled azimuth order. For fractional impact offset use $\chi_{\rm eq}=\ell_{c,\rm eq}\epsilon/\kappa,\quad\epsilon=(\ell-\ell_{c,\rm eq})/\ell_{c,\rm eq}$. For fractional full polar count the conversion on a non-equatorial ray is $\Lambda/(2T)=n/2+O(1)$. Exact equatorial rays have no discrete polar turns.

Both sectors have prograde azimuth of order $\kappa^{-1}$ and leading time equal to $2M$ times the azimuth. They come from different turns and radial polynomials. The inclined transition has $r_t/M-1=O(\kappa^{2/3})$, $q\to3$ and a cubic normal form with independent radial label and width. Its equatorial impact offset would be $B-\sqrt3\to-\sqrt3$, outside the equatorial return interval. In the equatorial fixed-$B$ regime the co-rotating lapse instead has $\Delta t_{\rm eq}/M-2\Delta\phi_{\rm eq}=2\sqrt3\log(1/\kappa)+O(1)$ for fixed finite endpoints. To see the coefficient, in the overlap $\kappa\ll r-1\ll1$ the exact difference kernel is $3+O(r-1+\kappa/(r-1))$, and $\sqrt{\mathcal R}=\sqrt3(r-1)[1+O(r-1+\kappa/(r-1))]$. Integrate each leg from a fixed large multiple of $\kappa$ to a small fixed radius gap, with bounded errors at both ends. This comparison keeps $B$ in a positive compact subset of $B>\sqrt3$. Neither sector substitutes for the other's fixed-spin strong-deflection law, where approaching a double root at fixed spin produces the usual logarithm. [Convention and literature crosswalk](../stage29/conventions.md)

## Numerical checks

The finite event solver uses a turning-point quadrature with the exact reference impacts and both finite legs. A separate 55-digit calculation solves the original Kerr potentials for four rays, integrates time and azimuth separately, and uses direct polar integrals. Its largest relative difference among clock, azimuth, time, and difference lapse is below $7.4\times10^{-12}$. The exact discrete count is recovered in all 12 event rows. On two sequences at $s=2$, $b(\Delta t/M-2\Delta\phi)$ decreases from $9.48$ and $9.71$ at $n=20$ to $4.488$ and $4.495$ at $n=640$, toward $2\mathcal H_*=4.32436$. The fixed actual $(X,\delta)=(1.25,0.018)$ sweep gives $(\kappa\Phi_r-\Psi_0)/b^2$ between $-1.091$ and $-1.049$ for the five sampled spins. Moving the endpoints from $(10,30)$ to $(15,60)$ changes the unscaled radial difference lapse by about $37.406$ for those same rays. These checks resolve the different size of the endpoint term at the benchmark and in the asymptotic regime.

| $(s,\nu)$ | Model mean of $\kappa\Delta\phi/(2\pi)$ | Model standard deviation | Model mean of $\kappa\Delta t/M$ |
|---|---:|---:|---:|
| $(1,-1)$ | 0.02702 | 0.00594 | 0.33957 |
| $(2,0)$ | 0.22753 | 0.05411 | 2.85925 |
| $(4,1)$ | 1.02272 | 0.36149 | 12.85182 |

These are numerical integrals of the leading measure. The cutoff at $X=28$ changes the lowest-order example's mass by about $0.62\%$ relative to $X=144$. The cutoff check and model tail are important when evaluating small $s$. For equatorial $B=2$, the exact numerical $\kappa\Delta\phi$ approaches $2.63391579$, and the difference lapse after subtracting $2\sqrt3\log(1/\kappa)$ approaches about $49.82$ at the original endpoints. [Replay](reproduce.py) · [Numerical records](results/observables.json)
