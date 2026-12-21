# First finite-order correction for an extended equatorial disk

## Result and hypotheses

Use the exact polar-order event, the ZAMO sky and the phase center of the [manuscript](../../manuscript/main.tex). Take $x_e=X$, $h=\sqrt X$, $\ell_e=1/(n\gamma'_e)$, and $z=(x_0-X)/\ell_e$ in the [Stage 46 regime](../stage46/finite_bin_theory.md). The parameters $s$ and $\tau_{\rm edge}$ stay in compact subsets of $(0,\infty)$. Thus $h\sim(s\tau_{\rm edge}/n)^{1/3}$, $\ell_e=O(h^4)$ and $\kappa^2=O(X^9)$. Constants in the estimates can depend on the fixed geometry, window and Fourier index. We use the order chart, tail bounds and exponentially small radial-width estimates established in the manuscript and Stage 46. No numerical values of remainder constants are assumed.

The main case is $R_o=30$, $R_s=10$, $W=1$, $R_-=1.24$, $R_+=10$, and transmission $\mathcal T=1$ or $1/2$. The same argument works on a fixed closed annulus $1<R_-<R_+<R_o$ with bounded piecewise $C^1$ weight with bounded derivatives and finitely many jumps, nonresonant incoming endpoints, and positive limiting transmitted integral. Use a fixed rectangular longitude window $f$ of positive width and set $\phi_{o,0}=0$. This correction is for images grouped by polar turning count. Grouping by equatorial crossings requires a different sign factor.

Write $y=\mathcal Y(R)=\tfrac12\sqrt{(R+3)/(R-1)}$, $y_s=\mathcal Y(10)$, and let $\langle\cdot\rangle$ denote the normalized average over $[\mathcal Y(R_+),\mathcal Y(R_-)]$ with weight $W(R)\mathcal T^{N_{\rm pre}^*(R)}$. Let $M_0$ denote the unnormalized integral of that weight in $y$. Define

$$
r_m(y)=e^{im[J(R)-J(10)]/2},\qquad
\beta_m=mH_*/4,\qquad
F_m=\frac{1}{2\pi}\int_0^{2\pi}f(\phi)e^{-im\phi}\,\mathrm d\phi.
$$

Here $J(R)=\sqrt{(R-1)(R+3)}+4\operatorname{asinh}(\sqrt{R-1}/2)$. Define $Q_m$ as the disk integral of $e^{im\chi}$ with the emission and transmission weights, divided by the **geometric reference sphere area** $G_{\kappa,n}$. Thus $Q_0=A_{\rm d}/G_{\kappa,n}$ and $c_m=Q_m/Q_0$.

**First correction.** For each fixed integer $m$,

$$
\begin{aligned}
Q_m={}&\frac{M_0 F_m}{T_*}\left\{
\cos\beta_m\,\langle r_m\rangle\right.\\
&\left.+h\left[-2\cos\beta_m\,\langle(y-y_s)r_m\rangle
 -i\left(\frac{11m}{2}\cos\beta_m+T_*\sin\beta_m\right)
 \langle r_m\rangle\right]\right\}+O(h^2).
\end{aligned}
$$

When the leading normalized coefficient $c_{m,*}$ is nonzero, this implies

$$
\frac{c_m}{c_{m,*}}=1+hL_m+O(h^2),\qquad
L_m=-2\frac{\langle(y-\langle y\rangle)r_m\rangle}{\langle r_m\rangle}
     -i\left(\frac{11m}{2}+T_*\tan\beta_m\right).
$$

In particular the coefficient of $h$ in $|c_m|$ is $|c_{m,*}|\Re L_m$, and that in the argument relative to $c_{m,*}$ is $\Im L_m$. A vanishing real part would suppress the leading magnitude correction. The imaginary term from the common gap and sign asymmetry does not affect the magnitude at this order. For $m=0$ one has $Q_0/Q_{0,*}=1-2h(\langle y\rangle-y_s)+O(h^2)$.

## 1. Local measure and transmission

Truncate the fold at $z=K\log(1/h)$ with $K$ sufficiently large. One polar bin contains at most one emission crossing. The necessary clock inequality evaluated at $R_+$ bounds all contributing widths on either leg. On the near sheet it gives $w\lesssim x_0^2 e^{-n\gamma(x_0)}$ by the radial clock estimate. Taking the entire width up to that bound costs at most an extra $O(1/h)$ relative to the integrated order thickness on the retained scale. The exponential near-tail majorant of Appendix C still beats any prescribed power by increasing $K$. The far bound $O(e^{-c/b})$ is negligible relative to the order area. For the compact and logarithmic core the turning point lies below $R_-$, and the incoming phase is bounded, so a high-order crossing there must be outgoing. Below $P(z)$ denotes a fixed polynomial in $1+z$, allowed to change between estimates. Its integral against $g_0(z)=e^{-z}/\sqrt{\pi z}$ is finite.

Take sign $\sigma=\pm1$. The crossing phase relative to the launch determines the number $n+\sigma/2-\sigma d$ of traverses in half-period units, with $d=O(h^2\sqrt z)$ the observer offset. At fixed $x=x_0$ the width is

$$
w_R=\mathcal A_R(x)\exp[-\gamma(x)(n+\sigma/2-\sigma d)]\,[1+O(h^N)]
$$

for arbitrarily large fixed $N$. The logarithmic width derivative of the order phase is $-\gamma(x)^{-1}[1+O(h^N)]$. The estimates of [Stage 46, step 1](../stage46/finite_bin_theory.md) apply uniformly in the endpoint $R$ because the annulus is fixed away from the limiting horizon. Differentiating the crossing condition in the **endpoint radius**, at fixed fold label, gives the absolute width Jacobian $w_R\gamma/[T\sqrt{\mathcal R(R)}]$ up to this same relative precision. The regularity of the endpoint gives

$$
\frac{\mathrm dR}{T\sqrt{\mathcal R(R)}}=
\frac{|\mathrm dy|}{T_*}[1+O(h^2 P(z))]
$$

as positive measures, with the bounds ordered appropriately. The first-order effect of the different radial endpoint comes from Eq. (C1) of the manuscript,

$$
\frac{\mathcal A_R(x)}{\mathcal A_{10}(x)}
=\frac{F_c(R-r_c)}{F_c(10-r_c)}
=1-2h(y-y_s)+O(h^2P(z)).
$$

Indeed $F_c(R-r_c)=4x[1-2y\sqrt x+O(x)]$ on the annulus. The sign-dependent exponential is $1-\sigma T_*h+O(h^2P(z))$ after removing $e^{-n\gamma}$. The sphere mass uses both signs integrated over their phase bins, so the corresponding first-order odd term cancels. The normalized spherical radial weight of Stage 46 is $g_0(z)[1+O(h^2P(z))]$. Combining these facts gives the unmasked disk measure per sign, in units of $G_{\kappa,n}$,

$$
\frac{g_0(z)\,\mathrm dz\,|\mathrm dy|}{2T_*}
\left[1-h\{2(y-y_s)+\sigma T_*\}+O(h^2P(z))\right].
$$

The incoming phases differ from their limits by $O(h^2P(z))$ because both radii stay away from the turn, the polar period changes by $O(x)$ and the launch offset is $O(h^2\sqrt z)$. The integer count then stabilizes at the nonresonant endpoints. At an outgoing blocking transition the limiting phase has slope $-1/T_*$ with respect to $y$. All such transitions together differ from their limiting classification only in intervals of total length $O(h^2P(z))$. The count may therefore be replaced by $N_{\rm pre}^*$ in these bounded integrals at second-order cost.

## 2. The time–azimuth gap

Let $D=\mathsf t-2\Delta\phi$, $H=\tau-2\varphi$, and $D_{\rm c}=nH(X)+J(10)+J(30)$. Only the following terms contribute at order $h$,

$$
\frac{D-D_{\rm c}}2=
\frac{J(R)-J(10)}2+\sigma\frac{H_*}4+h(z-6)+O(h^2P(z)).
$$

For the spherical half-period, the null action gives $\tau=\ell\varphi+\int_{\theta_-}^{\theta_+}\sqrt\Theta\,\mathrm d\theta$. Differentiation of the spherical radial equation gives $q'/2=-(aP_c/\Delta_c+\ell-a)\ell'$. Consequently the angular action derivative is $-\ell'\varphi$, since the endpoint terms vanish and $\partial_x\Theta=q'-2\ell\ell'\cot^2\theta$. Thus $H'=(\ell-2)\varphi'$. Using $\ell-2=-x^2+O(\kappa^2/x)$ and $\varphi'=-2T_*/x^2+O(1)$ on the retained tube gives

$$
n[H(x)-H(X)]=2hz+O(h^3P(z)),
$$

because $n\ell_e=1/\gamma'_e=h/T_*[1+O(h^2)]$. Equatorial reflection makes the turn-to-equator gap exactly half of a half-period at zero launch offset. Displacing the launch costs $O(d)$ for the bounded gap rate. The resulting end correction to $D$ is $\sigma H_*/2+O(h^2P(z))$.

For the subtracted radial gap, put $t=r-1$ and $a_R=R-1$. The exponentially small width and anchor displacement can first be dropped as in [Stage 46, step 4](../stage46/finite_bin_theory.md), applying the subtracted radial kernels for time and azimuth separately. At extremality the spherical kernel $K_D=(2+t)^2+x^2(2+t)/t$. Subtracting $K_D(x)$ and removing the double root gives, on one leg,

$$
\int_x^{a_R}\frac{4+t+x-2x/t}{\sqrt{4t+(t+x)^2}}\,\mathrm dt
=J(R)-6\sqrt x+O(x).
$$

To check the estimate, replacing the denominator by $\sqrt{4t+t^2}$ gives uniform relative error $O(x)$ on $t\ge x$. The removed integral of the limiting kernel over $[0,x]$ is $4\sqrt x+O(x^{3/2})$. The term $-2x/t$ integrates to $-2\sqrt x+O(x)$ by using $1/\sqrt{4t+t^2}=1/(2\sqrt t)+O(\sqrt t)$. Finite spin changes the relative double-root quotient by $O(\kappa^2/x^3)$. In $K_D=(t(2+t)+(1-a)^2)P/\Delta$, the $t$ derivative of the difference from the extremal kernel is $O(\kappa^2/x^3)$ or smaller for $x\le t\le a_R$, by $P=2t+t^2+x^2-2\kappa^2(1+1/x)$ and $\Delta=t^2-\kappa^2$. After subtraction at $x$ the mean value bound cancels the factor $t-x$. The remaining denominator is bounded below by $2\sqrt t$. These finite-spin effects are $O(x^6)$ or smaller here. Summing the two legs yields $-12h+O(h^2P(z))$ in $D$.

## 3. Why a fixed annulus permits a rate for longitude averaging

A derivative in the emission radius avoids the singular density at $z=0$. Fix $z$ and the sign. In each lapse subtract its spherical radial value at $r_c$, and replace the remaining integral by the spherical zero-width expression. The same exponential width estimate as for $D$ gives absolute error $O(h^N)$ for arbitrarily large fixed $N$, including the angular terms. The crossing fixes the total polar phase, so at this fixed label its spherical linear lapse and angular primitive are **independent of the emission radius**. The resulting smooth proxy for $\Psi=(1-2\Omega_o)\Delta\phi-\Omega_o D$ has derivative

$$
\partial_y\Psi_{\rm sph}=
-\frac{\sqrt{\mathcal R_*(R)}}{\sqrt{\mathcal R_c(R)}}\left[
(1-2\Omega_o)(K_\phi^c(R)-K_\phi^c(r_c))
-\Omega_o(K_D^c(R)-K_D^c(r_c))
\right].
$$

Here $\mathcal R_c$ is the finite-spin radial potential at the spherical impacts. Since $K_\phi^c(r_c)=2a(1+x)/x$, this derivative equals $2(1-2\Omega_o)/x+O(1)$. Its $y$ derivative is $O(1)$ because the potential ratio is $1+O(x)$ in the $C^1$ norm on the fixed annulus. The inverse slope and its total variation are therefore $O(x)$ uniformly in the label. A uniform phase perturbation $O(h^N)$ changes the rectangular-window decision only within $O(h^N)$ of the edges modulo $2\pi$. These preimages have total radial length $O(h^N)$ by the inverse slope and $O(1/x)$ cycles.

The periodic function $f(-\Psi)e^{im\Psi}-F_m$ has a bounded primitive. Integration by parts in $y$ against the smooth proxy phase, splitting at the finite radial jumps, gives a bound $O(x)$ times the supremum plus total variation of the slow amplitude. In the truncated expansions of steps 1 and 2 that amplitude has bounded variation $O(P(z))$. The discarded terms already cost $O(h^2P(z))$ in absolute value. Thus replacement of the longitude test by $F_m$ costs $O(h^2)$ after radial-label integration. This argument uses a fixed annulus of positive extent. A source confined to a single radius lacks that integration interval.

## 4. Combining the terms

With $\chi=\Psi+(D-D_{\rm c})/2$ the gap contributes the factor $r_m e^{i\sigma\beta_m}[1+imh(z-6)]$ to first order. The Gamma mean $\int z g_0\,\mathrm dz=1/2$ gives the common phase coefficient $-11m/2$. The two sign weights yield $\cos\beta_m-ihT_*\sin\beta_m$. Multiplication by the radial measure and normalization by the zeroth mode give the stated formulas. The calculation keeps the complex coefficient until the final magnitude and angle projections.

The [coefficient code](average.py) evaluates one-dimensional integrals with no fitted coefficients. The [multi-order comparison](convergence.md) distinguishes the physical windowed sample, the exact-cycle averaging approximation, and its first-order expansion.
