# WP1. Radial normal form, polar events, and screen scaling

Use $M=E=1$, $a=\sqrt{1-\kappa^2}$, $b=\kappa^{1/3}$, $x=r_c-1$, $X=x/b^2$, and $H=X+X^{-2}$. The rays are initially inward on the local ZAMO sky at $R_o=30$, return through an exterior radial turn and meet $R_s=10$. The shell is the physical spherical arc $q_c\ge0$ with the specified positive normal width $w$. The main domain for the critical-family single-order theorem remains $1\le s=nb\le6$, $i=i_*+b^2\nu$, $|\nu|\le1$.

## 1. Double root and the actual half-period minimum

Write $\mathcal R=P^2-\Delta_r D$, $P=r^2+a^2-a\ell$, $\Delta_r=(r-1)^2-\kappa^2$, and $D=q+(\ell-a)^2$. On the exterior spherical branch, $\mathcal R(r_c)=\mathcal R'(r_c)=0$ and $P_c\ne0$. These give $P_c=2r_c\Delta_c/x$ and $D=4r_c^2\Delta_c/x^2$. With impacts held fixed in the radial derivative, the established identity is

$$
\frac{\mathcal R''(r_c)}2=4r_c^2+2P_c-D=4r_c\left(x+\frac{\kappa^2}{x^2}\right).
$$

The Mino-time radial growth rate is $\lambda_r=\sqrt{\mathcal R''/2}$. Let $u_\pm$ be the roots in $u=\cos^2\theta$ of the polar numerator $q-(q+\ell^2-a^2)u-a^2u^2$. Then $T=2K(u_+/u_-)/(a\sqrt{-u_-})$ is the polar half-period in Mino time and $\gamma=\lambda_r T_c$ is the radial exponent per such half-period, with $T_c$ evaluated on the spherical orbit. At $(a,\ell,q)=(1,2,3)$, $u_\pm=-3\pm2\sqrt3$. Denote this period by $T_*$ and set $\alpha_T=\partial_q\log T(1,2,3)$. At fixed $(a,\ell)=(1,2)$, put $W=-u_-$ and $V=u_+$. The two functions satisfy $W_q/W=V_q/V=1/6$ at $q=3$, directly from $W,V=(\sqrt{(q+3)^2+4q}\pm(q+3))/2$. Hence the elliptic parameter $-V/W$ is stationary and $\alpha_T=-1/12$.

The factor $H$ diverges at both ends of $X>0$. On the physical arc the bounded impacts and the angular quadrature give a spin-independent positive lower bound on $T_c$, including its continuous equatorial endpoint values. Indeed, after $\cos\theta=\sqrt{u_+}\sin\chi$ the period is $2\int_0^{\pi/2}(-a^2u_-+a^2u_+\sin^2\chi)^{-1/2}d\chi$. The squared denominator is uniformly bounded above. Hence a minimizer of either $\lambda_r$ or $\gamma$ belongs to a fixed compact $X$ interval as $b\to0$, by comparison with the orbit at $X_*=2^{1/3}$. On this compact set $r_c=1+b^2X$, $q_c=3+b^2g(X)+O(b^4)$, $\ell_c=2+O(b^4)$, $g(X)=8X-4/X^2$. The expansions and their first two $X$ derivatives follow from smoothness of the exact potentials and complete elliptic integral at the limiting impacts. In particular,

$$
\frac{\gamma^2}{4b^2T_*^2}
=H(X)\left[1+b^2\{X+2\alpha_T g(X)\}+O(b^4)\right].
$$

Since $H'(X_*)=0$, $H''(X_*)=6/X_*^4>0$ and $g'(X_*)=12$, uniform convergence and the local implicit equation for the derivative give unique global minima for sufficiently small $b$, with

$$
\begin{aligned}
x_{\lambda}&=b^2X_*-\tfrac12 b^4 X_*^2+O(b^6),\\
x_{\gamma}&=b^2X_*+\tfrac12 b^4 X_*^2+O(b^6),\\
\lambda_{\min}&=2b\sqrt{3X_*/2}\,[1+O(b^2)],\qquad
\gamma_{\min}=2bT_*\sqrt{3X_*/2}\,[1+O(b^4)].
\end{aligned}
$$

The two radius shifts have opposite signs. The term of relative order $b^2$ in $\gamma_{\min}$ also vanishes because $g(X_*)=6X_*$. The above minima are over the spherical arc. For a critical-family observer with fixed $\nu$, let $X_e$ satisfy $g(X_e)+c_i\nu=0$. The leading $X$ of the visibility-constrained minimum on the spherical arc is $\max(X_*,X_e)$, and the minimum coefficient in $\gamma/b$ is $2T_*\sqrt{H(\max(X_*,X_e))}$. Indeed all minimizers stay in a compact $X$ interval by comparison with a fixed visible $X>X_e$. The visibility condition converges there to the half-interval $X\ge X_e$, and interior visible labels can approach its edge arbitrarily closely. Minimizing $H$ on that interval yields the result. The leading location switches at $\nu=-6X_*/c_i$. The growth rate here is in Mino time. The Boyer–Lindquist time exponent on the orbit is $\gamma/\tau$, where $\tau$ is the time elapsed per half-period. It scales as $b^3=\kappa$ at fixed transition label. [Fixed-spin conventions, Eqs. (42)–(44), (49), (52)](https://arxiv.org/html/1910.12873v2) · [WP0 comparison](../stage29/conventions.md)

## 2. Width, actual turn, and compact event inverse

The exact impacts are

$$
\begin{aligned}
\ell_c&=(2-x^2+\kappa^2+2\kappa^2/x)/a,\qquad
q_c=(1+x)^3(3-x-4\kappa^2/x^2)/a^2,\\
\ell&=\ell_c+w\sqrt{1+x}(2-x)/(2a),\qquad
q=q_c\left(1+\frac{wx}{2(1+x)^{3/2}}\right)^2.
\end{aligned}
$$

At $r=1+b^2Y$, the spherical potential is $O(b^6)$ while its width derivative is $-4b^2Y+O(b^4)$ on bounded $X,Y>0$ at $w=0$. Their balance gives $w=b^4\delta$. The exact rescaled polynomial and its compact parameter derivatives converge to

$$
F(Y)=4[(Y-X)^2(Y+X^{-2})-\delta Y].
$$

On $Y>X$, put $p=Y-X$. The positive turn solves $\delta=p^2(p+H)/(p+X)$, strictly increasing from zero to infinity in $p$. The simple finite-spin root $Y_b$ exists by the implicit function theorem, with $Y_b=X+p+O(b^2)$ on each compact $X,\delta>0$. Put $Y=Y_b+u^2$. The exact regularized denominator squared is $Q_b=A_b+B_bu^2+4r_tu^4+b^2u^6$, where $r_t=1+b^2Y_b$, $A_b=\mathcal R'(r_t)/b^4$ and $B_b=\mathcal R''(r_t)/(2b^2)$. In the limit $A=4(3p^2+2Hp-\delta)$, $B=12p+4H$. Both are positive. For example, one can write $A=8p^2+4(H+X)p+4(H-X)Xp/(p+X)$, which also proves $A_p>0$. Thus the positive-coefficient exact quartic in radial displacement has no further exterior root beyond $r_t$ for sufficiently small $b$ on the core.

The scaled clock tends to the model two-leg integral

$$
J_0(X,\delta)=\frac4{T_*}\int_0^\infty\frac{du}{\sqrt{A+Bu^2+4u^4}}.
$$

Here $b\Lambda$ is the sum of two exact integrals $2\int_0^{\sqrt{R_j-r_t}/b}Q_b^{-1/2}du$. On each fixed positive compact in $(X,\delta)$, the $O(b^2)$ coefficient changes are differentiable, and $Q_b$ is bounded below by a positive multiple of $1+u^4+b^2u^6$. Splitting at a constant times $1/b$ bounds the sextic perturbation and the omitted tail by $O(b)$ in the scaled integral. For example the former is controlled by $b^2\int_0^{1/b}u^6(1+u^4)^{-3/2}du=O(b)$. Parameter derivatives with respect to $X,v=\log\delta$ have the same bound by differentiating the regularized polynomial. The moving endpoint adds $O(b^3)$ for a first parameter derivative. Since $A_p,B_p>0$, $\partial_v J_0<0$. At small $\delta$ there is a logarithmic divergence. At large $\delta$, rescaling $u$ by $\sqrt p$ gives $J_0\asymp\delta^{-1/4}$. Thus the inverse root $\delta_s$ at every $s>0$ exists and has nonzero slope.

Let $\varphi_\sigma$ denote the initial polar phase in half-period units, with turns at half-integers. The exact single-order event is $E=\Lambda/T+\varphi_\sigma=n+j_\sigma-1/2+t$, with $j_\sigma=\lfloor\varphi_\sigma+1/2\rfloor$ on the regular branch and $0<t<1$. Endpoints can be assigned by the half-open convention, with sign-wise one-sided closures at the observer fold. At fixed label $y=X$ for an ordinary inclination or $y=Z=\sqrt{\Theta_i}/b$ at the critical fold,

$$
\partial_t v=\frac1{E_v|_y},\qquad
\partial_y v=-\frac{E_y|_v}{E_v|_y}.
$$

On the folded chart $\Theta_i=q+a^2\cos^2i-\ell^2\cot^2i=b^2[g(X)+c_i\nu+O(b^2)]$ with $c_i=\Theta_*'(i_*)$, $\Theta_*=\Theta_i|_{(1,2,3)}$ and $\Theta_*(i_*)=0$. Its $X$ derivative divided by $b^2$ tends to $g'(X)>0$. At fixed $Z$, the implicit label derivative is $x_v=-\Theta_v/\Theta_x$, hence $X_v=O(b^2)$. The complementary polar phase is smooth in the signed square root $bZ$, since the angular turning root is simple. It follows from the compact clock estimates that $bE_v|_y\to\partial_v J_0$ on both charts (on the fold use the limiting $X_0(Z,\nu)$). Bracketing the model root by slightly lower and higher $\delta$ proves local continuation for every phase in the bin. The earlier full-support proof includes possible roots outside this local inverse and the remaining labels. [Full support and sign](../stage23/closure_proof.md#2-full-phase-existence-exactly-one-near-root-per-sign)

## 3. Exact screen Jacobian and the four powers

At $R=R_o$ set $\Delta=\Delta_R$, $\Sigma=R^2+a^2\cos^2 i$, $\mathcal A=(R^2+a^2)^2-a^2\Delta\sin^2 i$, and $C_o=\Sigma\sqrt{\Delta}/(\sqrt{\mathcal A}\sin i)$. The ZAMO tangent sky slopes are $\alpha=-C_o\ell/\sqrt{\mathcal R_o}$ and $\beta=\sigma\sqrt{\Delta\Theta_i}/\sqrt{\mathcal R_o}$. In coordinates $(\ell,\Theta_i)$ write $\mathcal R_o=D_o-\Delta\Theta_i$, with $D_o=P_o^2-\Delta(\ell/\sin i-a\sin i)^2$. Differentiation of the slopes gives the one-sign solid-angle factor $S_o/\sqrt{\Theta_i}$, where

$$
S_o=\frac{C_o\sqrt\Delta\,|D_o-(\ell/2)\partial_\ell D_o|}{2\mathcal R_o^2(1+\alpha^2+\beta^2)^{3/2}}.
$$

The bracket equals $(R^2+a^2)P_o+a\Delta(\ell-a\sin^2 i)$, positive on the stated band at $R=30$. The map $(\ell,q)\mapsto(\ell,\Theta_i)$ has unit determinant. Differentiating the exact impact map gives the second factor $B_o=|\partial(\ell,q)/\partial(x,w)|$,

$$
B_o=\frac{8r_c^{3/2}(x+\kappa^2/x^2)}{ax}
\left(1+\frac{wx}{2r_c^{3/2}}\right)
\left(1+\frac{3wx}{8(x+\kappa^2/x^2)\sqrt{r_c}}\right).
$$

The width-phase Jacobian contributes $w/|E_v|_y$ at fixed label. The single-branch event densities in $dX\,dt$ and $dZ\,dt$ are therefore

$$
\rho_X=\frac{b^2 S_o B_o w}{\sqrt{\Theta_i}|E_v|_X},\qquad
\rho_Z=\frac{2b S_o B_o w}{|\Theta_x||E_v|_Z}.
$$

The second formula uses $x_Z=2b^2Z/\Theta_x$ at fixed width and extends at $Z=0$. In the limit $B_o\to8H/X=g'(X)$ and $\Theta_x\to g'(X)$ so the one-sign fold coefficient is $2S_*\,\delta_s/(-J_{0,v})$, where $S_*$ is evaluated at the limiting observer and impacts. This gives the Stage 23 coefficient convention after summing signs. On an ordinary visible compact core the corresponding factor is $S_*(i)\,8H/X$ divided by $\sqrt{\Theta_*(i)}$, times the same width derivative.

| Physical selection | Fixed ordinary $i>i_*$ | Critical $i=i_*+b^2\nu$ |
|---|---:|---:|
| Cumulative scaled clock, or window of $O(1)$ in $s$ | $b^2 b^4=\kappa^2$ | $b^2 b^4/b=\kappa^{5/3}$ |
| One exact polar order | $b^2 b^4 b=\kappa^{7/3}$ | $b^2 b^4 b/b=\kappa^2$ |

The radial label contributes $dx=b^2dX$ and the impact width $dw=b^4d\delta$. The fold gives $b^{-1}$ and one event has scaled clock thickness $b$. This derivation only uses positive clock coarea. Global cumulative powers use Stage 7's tails. The critical exact-order full-shell power uses Stages 23 and 28. For ordinary exact order, this calculation proves the compact-core power. A global ordinary single-order argument requires its own tail and remains in WP2. [Cumulative bounds](../stage7/全壳屏幕极限与尾部控制.md) · [Critical exact-order theorem](../stage28/theory_draft.md)

## 4. Fixed-spin correspondence and breakdown of uniformity

Write $\delta_{\rm GL}$ for the fixed-spin azimuth per half-period, distinct from the scaled width $\delta$. The fractional full-period count is $\Lambda/(2T)$. The fixed-spin logarithmic law for returning rays in a regular screen chart is $\Lambda/T\sim-\gamma^{-1}\log|d|$, where $d$ is the local screen-normal offset, and the fixed-spin orbit lapses are $\delta_{\rm GL}$ and $\tau_{\rm GL}$. The near-root normal form matches the logarithm as $\delta\downarrow0$ at fixed $X$, since $p\asymp\sqrt\delta$ and integrating in $Y-X$ gives $J_0=-(2T_*\sqrt H)^{-1}\log\delta+O(1)$. The quadratic saddle requires $r_t-r_c$ small compared with $b^2H$ and $x$. For fixed positive $X,\delta$ neither ratio tends to zero with spin. The exact limiting $J_0$ as a function of $\log\delta$ is curved, as witnessed by its logarithmic growth at small width and its decay to zero as $\delta^{-1/4}$ at large width. Consequently the fixed-spin constant log slope cannot approximate the joint clock uniformly through this transition. [Fixed-spin distance, azimuth and time formulas, Eqs. (74), (89), (94), (99)](https://arxiv.org/html/1910.12873v2)

The lapse coefficients expose the same mechanism. Let $I=\int_{X+p}^\infty dY/\sqrt{F(Y)}$. On compact ray families $s\to J_0=2I/T_*$. In the exact separated radial azimuth and time kernels, the scaled leading numerators divided by $\Delta_r$ are $2/Y$ and $4/Y$, respectively, since $P=2b^2Y+O(b^4)$ for bounded $Y$. The tails in the regularized coordinate are dominated by $Q_b^{-1/2}$ times bounded scaled kernels (the finite endpoint radii are fixed). The angular lapse terms contribute $O(b^2)$ after scaling by $b^3$. Thus the leading azimuth and time on the compact scattering family are

$$
b^3\Delta\phi\longrightarrow\Psi_0=4\int_{X+p}^\infty\frac{dY}{Y\sqrt{F(Y)}},\qquad
b^3\Delta t\longrightarrow2\Psi_0.
$$

By contrast, freezing the kernels at the spherical orbit gives $b^2\delta_{\rm GL}\to2T_*/X$ and $b^2\tau_{\rm GL}\to4T_*/X$. Since $Y\ge X+p>X$, $\Psi_0<4I/X=2T_*J_0/X$. The scaled difference is strictly negative at finite $\delta$ and tends to zero as $\delta\to\infty$ since its magnitude is bounded by $4I/X$. A width-independent endpoint correction at fixed spin cannot capture this dependence over the transition. This compact leading-kernel comparison supplies a convention check for WP3. A full-shell conditional measure and the subleading lapse cancellation remain open. [Earlier compact azimuth kernel](../stage24/source_limit.md#2-the-fast-azimuth-on-a-compact-order-core)
