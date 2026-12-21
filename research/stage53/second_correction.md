# The second correction to finite-order equatorial disk harmonics

## Domain and result

Use the [Stage 50 setting](../stage50/first_correction.md) and the [manuscript's exact polar order](../../manuscript/main.tex). This calculation treats the three fixed annuli of Stages 47 and 50, the top-hat longitude window centered at $0.70$ with half-width $0.30$ radians, radial emissivity one, and the same geometric solid-angle weights. The transparent and half-transmitting inner disk share one incident crossing and at most one earlier return crossing. The broad and narrow disks have no intervening crossings. The proof assumes the exact-order geometry and tail estimates used in Stages 46 and 50. Work on compact positive windows of $s$ and $\tau_{\rm edge}$, with either held fixed for the numerical comparisons. The incident phases at both rims are separated from integers, and the limiting outgoing transition of the inner disk is separated from the rims. A transition at a rim requires a separate one-sided expansion.

Let $X=x_e$, $h=\sqrt X$, $x=x_0=X+\ell_e z$, $u=\sqrt z$ and $\ell_e=1/(n\gamma'_e)$. Then $h\sim(s\tau_{\rm edge}/n)^{1/3}$, $\ell_e=O(h^4)$ and $\kappa^2=O(h^{18})$. We use the exact finite $h$ throughout. The reference sphere radius and observer radius are $10$ and $30$ respectively, in units of $M$. Define

$$
y=\mathcal Y(R)=\tfrac12\sqrt{1+\frac4{R-1}},\quad
y_s=\mathcal Y(10),\quad y_o=\mathcal Y(30),\quad
b=y-y_s,\quad B(y)=\frac{(y^2-1/4)^2}{y^2}.
$$

The domain runs from $y_0=\mathcal Y(R_+)$ to $y_1=\mathcal Y(R_-)$ in increasing $y$. The symbol $b$ above is local to this note. Let $w(y)=\mathcal T^{N_{\rm pre}^*(R)}$ be the piecewise constant limiting transmission, $T_*$ the limiting half-period, $H_*$ the limiting half-period time–azimuth gap, $\sigma=\pm1$ the launch sign, $F_m=(2\pi)^{-1}\int f(\phi)e^{-im\phi}\,\mathrm d\phi$ and

$$
\beta_m=mH_*/4,\qquad r_m(y)=\exp\{im[J(R)-J(10)]/2\},\qquad
J(R)=\sqrt{(R-1)(R+3)}+4\operatorname{asinh}(\sqrt{R-1}/2).
$$

For an interior transition at $y_j=y_1-jT_*$ define

$$
d_j=\int_{y_j}^{y_1}\!\left[B(v)+\frac23\right]\mathrm dv
=\left[\frac{v^3}{3}+\frac{v}{6}-\frac{1}{16v}\right]_{y_j}^{y_1},
\qquad \Delta_j=w(y_j^-)-w(y_j^+).
$$

In particular, for the inner disk $y_j=0.8872613782\ldots$ and $d_j=3.1042651666\ldots$. At half transmission $\Delta_j=1/4-1/2=-1/4$. A positive displacement expands the more strongly attenuated interval.

**Proposition.** Let $Q_m$ denote the windowed disk moment of $e^{im\chi}$ in units of the unmasked sphere area of the same order, and $Q_0$ the corresponding selected area. For each fixed $m$,

$$
Q_m=q_{0m}+h q_{1m}+h^2 q_{2m}+O(h^3).
$$

Define the kernels

$$
\begin{aligned}
a_\sigma(y)&=-2b-\sigma T_*,\\
b_\sigma(y)&=2b^2+2\sigma T_*b+B(y)+\frac23-\frac{T_*^2}{6},\\
k_{0\sigma}&=1,\\
k_{1\sigma}&=a_\sigma-\frac{11im}{2},\\
k_{2\sigma}&=b_\sigma-\frac{11im}{2}a_\sigma
        +im(y+y_o+\sigma T_*/2)-\frac{123m^2}{8}.
\end{aligned}
$$

Then for $p=0,1,2$ the coefficients are

$$
\begin{aligned}
q_{pm}={}&\frac{F_m}{2T_*}
\sum_{\sigma=\pm1} e^{i\sigma\beta_m}
\int_{y_0}^{y_1}w(y)r_m(y)k_{p\sigma}(y)\,\mathrm dy\\
&+\mathbf1_{\{p=2\}}\frac{F_m}{T_*}\cos\beta_m
\sum_{j}\Delta_j d_j r_m(y_j).
\end{aligned}
$$

The second line is the moving transmission boundary. A complete-cycle average suffices for these coefficients. The difference between the actual window and that average is $O(h^{7/2})$, as [shown separately](window_term.md), and has an oscillatory leading term.

For $c_m=Q_m/Q_0$ with $q_{0m}\ne0$, set $U_m=q_{1m}/q_{0m}$, $V_m=q_{2m}/q_{0m}-U_m^2/2$, $L_m=U_m-U_0$ and $K_m=V_m-V_0$. In the phase branch continuous at the limit $c_{m,*}=q_{0m}/q_{00}$,

$$
\begin{aligned}
\log(c_m/c_{m,*})&=hL_m+h^2K_m+O(h^3),\\
\lvert c_m\rvert&=\lvert c_{m,*}\rvert
\left[1+h\Re L_m+h^2\left(\Re K_m+\tfrac12(\Re L_m)^2\right)\right]+O(h^3),\\
\arg(c_m/c_{m,*})&=h\Im L_m+h^2\Im K_m+O(h^3).
\end{aligned}
$$

The estimates give orders of remainders. No finite-spin interval constants are claimed.

## 1. Area density through second order

As in [Stage 50](../stage50/first_correction.md), keep $0\le z\le K\log(1/h)$ and enlarge $K$ to make the omitted relative mass smaller than any prescribed power, using the exterior-clock bound at $R_+$. Throughout, a polynomial $P(z)$ in $1+z$ can vary between estimates. On this tube $x=X+O(h^4z)$, $\sqrt x=h+O(h^3z)$, and replacing the exponentially narrow width by its spherical intercept form costs $O(h^N)$ for arbitrarily large fixed $N$. These statements hold uniformly in the emission radius on each closed annulus.

At fixed $x$, the ratio between the disk density for sign $\sigma$ and the sum of the two spherical-bin densities at this same label has three factors. First the radial intercept ratio is

$$
\frac{\mathcal A_R(x)}{\mathcal A_{10}(x)}
=1-2bh+2b^2h^2+O(h^3P(z)).
$$

Indeed the radial primitive of Eq. (C1) gives $\partial_y\log F_c(R-r_c)=-\lambda_r\sqrt{\mathcal R_*(R)/\mathcal R_c(R)}$ with $\lambda_r=2\sqrt{x}[1+O(x)]$. The potential ratio is $1+O(x)$ and there is no term of order $h^2$ in the logarithm.

Second, at fixed $t=R-1>0$ the extremal spherical potential is $(t-x)^2[4t+(t+x)^2]$. Thus its inverse-square-root ratio against the limiting potential is $1+x[1/t-1/(t+4)]+O(x^2)=1+xB(y)+O(x^2)$. The discarded finite-spin term is smaller, uniformly on the fixed annulus.

For the polar period put $A_\theta=q+\ell^2-a^2$, $D_\theta=\sqrt{A_\theta^2+4a^2q}$, $W_\theta=(A_\theta+D_\theta)/2$ and $V=q/W_\theta$. The substitution $\cos\theta=\sqrt V\cos v$ gives $T=2K(a^2V/D_\theta)/\sqrt{D_\theta}$ in the elliptic parameter convention. Since $q=3+8x+O(x^2)$ and $\ell=2+O(x^2)$, the four quantities $A_\theta,D_\theta,W_\theta,V$ all have relative factor $1+4x/3+O(x^2)$. The elliptic parameter has no linear term, so $T(x)=T_*[1-2x/3+O(x^2)]$. This gives the width Jacobian factor

$$
\frac{\sqrt{\mathcal R_*(R)}}{T(x)\sqrt{\mathcal R_c(R)}}
=\frac{1}{T_*}\left[1+h^2\{B(y)+2/3\}+O(h^4P(z))\right].
$$

Third, the integer crossing lies at polar phase $n+j_\sigma$ with initial phase $1/2+\sigma d$. The observer offset satisfies $d=O(h^2\sqrt z)$. The ratio of its width derivative factor to the integrated bin thickness, after dropping the common exponential, is

$$
\frac{\gamma e^{-\sigma\gamma(1/2-d)}}
{\sum_{\sigma'=\pm1} 2\sinh(\gamma/2)e^{-\sigma'\gamma(1/2-d)}}
=\frac12\left[1-\sigma T_*h-\frac{T_*^2}{6}h^2+O(h^3P(z))\right].
$$

Here $\gamma=2T_*h+O(h^3P(z))$. In particular the second-order sign-independent term contains the correction from the sphere normalization. Multiplication gives $(1+h a_\sigma+h^2 b_\sigma)/(2T_*)$ plus integrable error $O(h^3)$. The normalized spherical label density also has an $O(h^2)$ correction by [Stage 46](../stage46/finite_bin_theory.md). Its integral vanishes through that order. Its leading multiplier here is independent of $z$, so its first effect on a moment is $O(h^3)$.

## 2. The blocking boundary

The return phase elapsed between the inner rim and the emission radius is, up to exponentially small terms,

$$
\frac1{T_*}\int_y^{y_1}
[1+x\{B(v)+2/3\}+O(x^2)]\,\mathrm dv .
$$

The $j$th change of blocking count occurs when this equals $j$. Its uniform nonzero slope gives

$$
y_j(x)=y_j+h^2d_j+O(h^4P(z)).
$$

The incoming count is constant by the endpoint separations. The finite-width displacement of the outgoing transition is negligible by the same nonzero slope. In the smooth moment, shifting a jump to the right gives the left value minus the right value times the displacement. Only the leading density enters at order $h^2$. This proves the boundary term. For the oscillatory calculation the phase at the displaced jump must be retained, since its $y$ derivative is of order $h^{-2}$.

## 3. Gap at the equatorial crossing

Write $D=\mathsf t-2\Delta\phi$, $H=\tau-2\varphi$ and $D_{\rm c}=nH(X)+J(10)+J(30)$. The spherical radial residual on one leg at extremality admits the closed primitive

$$
\begin{aligned}
W(t)&=\sqrt{4t+(t+x)^2},\\
J_D(x,R)&=\big[W(t)+2\log(t+2+x+W(t))\\
&\hspace{34mm}+2\log(2+x+x^2/t+x W(t)/t)\big]_{t=x}^{R-1}.
\end{aligned}
$$

Its derivative is $(4+t+x-2x/t)/W(t)$ as required by the subtracted radial kernel. The primitive at the lower endpoint is $4\log 2+6\sqrt{x}+2x+O(x^{3/2})$. At the upper endpoint its value is $4\log 2+J(R)+(2+2y)x+O(x^2)$ by ordinary Taylor expansion at fixed $R$. Thus

$$
J_D(x,R)=J(R)-6h+2yh^2+O(h^3P(z)).
$$

Finite spin changes this by $O(\kappa^2/x^3)$ or less as in Stage 50. The spherical action identity $H'=(\ell-2)\varphi'$ gives $H'(x)=2T_*+O(x)$ and $n[H(x)-H(X)]/2=hz+O(h^3P(z))$. Also $H(x)=H_*+2T_*x+O(x^2)$ in this window. For the latter expansion one can set $\kappa=0$ before integrating the derivative from zero, since the finite-spin perturbation of the bounded spherical gap is $O(\kappa^2/x^2)$ on the retained tube.

The apparent $O(d)$ launch gap does not enter at second order. Its instantaneous Mino-time rate at the limiting northern turn, with $V_*=2\sqrt3-3$, is

$$
4+(3+V_*)-\frac4{1-V_*}=0.
$$

The radial and angular terms cancel there. Smoothness in the impacts and the even dependence on distance from the turning phase bound the rate throughout the launch interval by $O(x+d^2)$. The omitted launch gap is $O(d(x+d^2))$. The turn-to-equator term contributes $\sigma H(x)/4$ in the half-gap. Combining the two radial legs gives

$$
\frac{D-D_{\rm c}}2=\frac{J(R)-J(10)}2+\sigma H_*/4
+h(z-6)+h^2(y+y_o+\sigma T_*/2)+O(h^3P(z)).
$$

## 4. The second moment of the shear

Expand the complex phase through order $h^2$ and take the spherical leading label average $g_0(z)=e^{-z}/\sqrt{\pi z}$. It has $\mathbb E z=1/2$ and $\mathbb E z^2=3/4$, hence $\mathbb E(z-6)=-11/2$ and $\mathbb E(z-6)^2=123/4$. The second moment produces $-123m^2/8$ in the complex numerator. The cross term of the area tilt and the shear gives $-11im a_\sigma/2$. The remaining factors are the second-order area term, gap term and moving-jump integral. All Taylor remainders integrate against $g_0P$ at the displayed orders. The quotient and logarithm expansions then follow by expanding about the nonzero limiting coefficients.

[Coefficients and quadrature](coefficients.py) · [Numerical comparison](results.md)
