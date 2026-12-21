# From the physical annulus to finite spherical integrals

## Event and claim

Use the exterior-return band of the [manuscript](../../manuscript/main.tex), $R_o=30$, inner annulus $[1.24,10]$, unit radial weight, rectangular longitude window of half-width $0.30$ centered at $0.70$ and both signs of the observer's polar momentum. The reference section is the returning sphere at 10. Take $s=2$, $\tau_{\rm edge}=0.45$, $n\in\{2560,10240,40960\}$, $\kappa=(2/n)^3$ and the moving inclination of [Stage 49](../stage49/tube/reduction.md). The order counts polar turns to the *emission event*. Only exterior scattering trajectories in the specified band enter. The proof excludes plunging rays and does not cover a more extended outer rim, a different band, a redshift weight or an order defined by equatorial crossings.

Use $G_{\rm fe}$, $X=x_e$, $\ell_e=1/(n\gamma'_e)$ and the fold label $x$ of Stage 49. Define $u=\sqrt{(x-X)/\ell_e}$. On $0\le u\le\sqrt{32}$ keep the finite spherical impacts, complete and launch polar integrals, the logarithmic radial intercept, the spherical subtracted radial residuals, and the true rectangular longitude test of that spherical model. Write $G^s$ for the resulting reference-bin area and $N_m^s$ for the annulus numerator, both in units of $G_{\rm fe}$. Write $G,N_m$ for the corresponding *physical* integrals in the same units. For $\mathcal T=1,1/2$ and $m=0,1,2$,

$$
|G-G^s|<10^{-11},\qquad |N_m-N_m^s|<10^{-11}.
$$

This comparison uses the analytic lemmas and replayable interval budgets of [Stage 49](../stage49/tube/reduction.md). Its CDF theorem alone would not control a different emitter or a longitude test. We give the additional estimates here. The two absolute errors enter the normalized bound separately.

## 1. A necessary width, including both possible emitting legs

A ray in this return band reaching the annulus has its outer accessible radial turn at or below the emission radius. Continue it to the returning sphere at 10. This is possible whether the emission was inbound, at the turn, or outbound. The Mino lapse in polar half-periods to that sphere, $N_{10}$, satisfies $N_{10}\ge n-1$ because the lapse to the emission already does. No assertion that the sphere has polar order $n$ is needed. At fixed direction the unwrapped polar phase is monotone and the order bin contains just one integer equatorial phase. Hence even an upper bound charging all these directions once is valid.

The [direct quartic guard](../stage49/tube/width_check.py) uses just $N_{10}\ge n-1$ in its width inequality on $0<w\le0.01$, where $w$ is the physical normal coordinate. Smaller anchors than the certified floors are invisible. On the physical anchor range from the floor to $0.1$, $w/\xi^2<10^{-150}$, with $\xi$ the physical anchor displacement. All anchors from $0.09$ to 3 cost less than $10^{-190}G_{\rm fe}$ together, by the same full-band check. This treats the potentially nonlocal and inbound branches before restricting the emission to the returning leg. The chart and positive Jacobian in [Stage 49](../stage49/tube/reduction.md#coverage-and-angular-representation) apply, with $|\xi-x|\le 2w$. We may cover the overlap of the near and far estimates twice.

In the near region let $\mathcal A_{10}$ be the two-leg intercept to the sphere. The [logarithmic clock estimate](../stage49/tube/reduction.md#a-narrow-bracket-in-logarithmic-width) implies

$$
\log(\mathcal A_{10}(x)/w)
\ \ge\ (\gamma(x)-50000w)(n-1)-10^4 w-3\times10^{-47}.
$$

In fact the first factor multiplies $N_{10}$ before taking the lower bound. Since it is positive, a large upper bound on $N_{10}$ is unnecessary. Thus we can charge the entire width $0<w<1.001\,\mathcal A_{10}(x)e^{-(n-1)\gamma(x)}$. On the near tail $u^2>32$, compare this integrand with the **upper** density used in the [positive tail integral](../stage49/tube/reduction.md#independent-positive-tail-charges). Its common regular sky bound, taken on the whole width tube at fixed fold potential, and its exponential upper bound apply to this larger width range. The new sum of sign factors is at most $2(1.001)e^\gamma$. The old upper sign factor majorizes $(1-e^{-\gamma})(e^{\gamma d}+e^{\gamma(1-d)})\ge2(1-e^{-\gamma})$. Since $0.06<\gamma<1$, the pointwise ratio is below 50. The archived near tail is below $7\times10^{-15}G_{\rm fe}$. Thus the whole physical disk outside the core costs less than $3.6\times10^{-13}G_{\rm fe}$, including the far region. This argument uses only that the absolute disk weight is at most one.

## 2. Central clocks and counts

Use $y=\mathcal Y(R)=\frac12\sqrt{1+4/(R-1)}$, $y_o=\mathcal Y(30)$, $y_0=\mathcal Y(10)$ and $y_1=\mathcal Y(1.24)$. Let $\rho=\sqrt{\mathcal R_*(R)/\mathcal R_c(R)}$, $T$ be the spherical polar half-period, and set

$$
B(y)=\int_{y_0}^y\frac{\rho(v)}{T}\,\mathrm dv.
$$

The [geometry audit](bounds.py) encloses the full label interval and 512 closed subintervals of $[y_o,y_1]$. It gives $0.0007<x<0.006$, $1.18<T<1.25$, $0.97<\rho<1.06$ and $0.7<B'<1.2$. The launch amplitude sine is below 0.08, so $0\le d<0.08$ by its elliptic integral. Starting at phase $1/2+\sigma d$, the two incoming phases at $y_0,y_1$ lie respectively in $(0,0.8)$ and $(1.5,1.99)$. Also $1.1<B(y_1)<1.4$.

These inequalities are stable under the finite width. For $1.24\le R\le30$, $\mathcal R_*\ge0.24^3(4.24)$ and the ratio bound gives $\mathcal R_c>0.05$ before changing the anchor. The impact derivatives of Stage 49, or direct differentiation of its impact formulas on the central range, bound both partials of $\ell,q$ by 100. In $\mathcal R=P^2-\Delta[q+(\ell-a)^2]$ one has $|P|<910$, $\Delta<900$, $|\ell|<3$, so each partial of the potential is below $10^7$. Along the short comparison segment the potential stays above $0.04$ and the derivatives of the clock integrand $1/(T\sqrt{\mathcal R})$ are below $10^{10}$. We have used $|\partial T|<100$ and $T>1$. Even over length 30 the clock change is below $10^{-60}$, using $w<10^{-74}$. The launch phase changes by less than $10^4w$ at fixed polar potential. The turn is below $1.24$ by the positive-root bracket of Stage 49.

Consequently a high-order core emission is outbound and there is exactly one inbound blocker. For sign $\sigma$ the integer emission phase is $n+j_\sigma$, where $j_-=0$ and $j_+=1$. At emission the elapsed lapse is $n+\sigma/2-\sigma d_w$ in physical half-periods. The remaining outward lapse to the sphere is in $[0,1.4]$, so $N_{10}<n+2$. There is one earlier return blocker exactly when that remaining lapse is at most the total outward annulus lapse minus one, up to the convention on a rim tie.

## 3. Comparing decisions in an exact width coordinate

At fixed $x,\sigma$ use the actual $w$ to define

$$
U=\frac{\log(\mathcal A_{10}(x)/w)}{\gamma(x)}-n+\sigma d(x).
$$

Its exact Jacobian is $|\partial_U w|=\gamma w$. On the spherical model the disk interval is $U=\sigma/2+B(y)$ and the blocking boundary is $U=\sigma/2+B(y_1)-1$. For the actual event the variable $U_w=N_{10}-n+\sigma d_w$ instead uses the physical clock. On either event $|U_w-U|<10^{-43}$. For physical points this follows directly from the Stage 49 clock estimate with $N_{10}<2n$. For nominal trial widths the exponent is at least $(n-1)\gamma$, so the same nominal-width guard and anchor construction apply as in Stage 49. An upper nominal lapse $n+2$ still gives $N_{10}<2n$ by its one-sided inequality. No inversion or differentiation of a physical width residual is used.

Both disk endpoints and the blocking threshold can change decisions only within $10^{-40}$ of their three nominal $U$ values. On the common part the actual emission $y$ differs from its nominal value by less than $10^{-39}$ by $B'>0.7$. Equivalently the nominal density in $y$ is obtained with $\mathrm dU=(\rho/T)\,\mathrm dy$. This procedure also covers disconnected subsets of the actual widths.

## 4. Lapses and the longitude test

At equal emission radius the [subtracted time estimate](../stage49/tube/reduction.md#radial-residual-and-physical-time) applies unchanged. The shorter emitting leg still extends beyond the split $Y_m=10^{-48}$ and all absolute secant and derivative bounds hold on the entire radial interval to 30. The terminal polar phase at a disk crossing is the same integer in both models. The lapse factor multiplying the period differs by at most $10^4 w$. The two-leg bound in that proof therefore gives a time difference below $10^{-28}$.

For the azimuth the corresponding spherical secant of the radial kernel is

$$
\frac{K_{\phi,c}-K_\phi(r_c+v;\ell_c)}{v}
=\frac{a[(2r_c/\xi)(2\xi+v)-(2r_c+v)]}{(\xi+v)^2-\kappa^2}.
$$

Here $r_c=1+\xi$, $0\le v\le30$, $\xi>0.00065$, and the radial denominator exceeds $4\times10^{-7}$. Its absolute value is below $10^{12}$. Differentiating the numerator gives less than $2\times10^8$ and the logarithmic derivative of the denominator is below $4000$. Dividing by the radial quotient square root, at least $0.05$, gives an integrand below $10^{14}$ with anchor derivative below $10^{20}$ by the same bounds on $\lambda$ as in Stage 49. The impact perturbation of $K_\phi$ is below $10^{10}w$. These fit within the larger secant budgets used in the time proof. The angular phase rate is $T[-a+\ell/(1-\mu^2)]$. Since $V<0.5$ on the central spherical interval and the impact perturbation is tiny, $1-\mu^2>0.49$. The fixed-phase amplitude derivative bound $|\partial_m\operatorname{am}(2Kv\mid m)|\le4$ on a half-cycle, $|\partial m|,|\partial V|<100$ and periodicity give rate derivatives below $10^5$. Even multiplying this by $2n$ and $3w$ costs below $10^{-62}$. The constant radial rate $2ar_c/\xi$ and its derivative are bounded by $10^4$ and $10^7$. Together these estimates give azimuth error below $10^{-27}$.

For $\Psi=(1-2\Omega_o)\Delta\phi-\Omega_o D$, $D=\mathsf t-2\Delta\phi$, the spherical phase derivative satisfies $100<\Psi_y<5000$ and $|D_y|<5000$ by the geometry audit. The additional radius shift is consequently negligible. Both $\Psi$ and $\chi=\Psi+(D-D_{\rm c})/2$ change by less than $10^{-23}$ rad. On the full annulus of $y$ length below 2, fewer than 2000 translates of either window edge can occur. The preimages of their $10^{-23}$ neighborhoods have total radial length below $10^{-20}$ and $U$ length below $2\times10^{-20}$. This estimate needs no regularity of the mask at an edge.

## 5. Combining absolute errors

On all relevant comparison strips the nominal width density at fixed label and sign is proportional to $e^{-\gamma U}$. The physical sky correction is below $10^{-68}$ in relative value by the Stage 49 fixed-potential guard. Both densities are below 25 times the nominal reference unit-bin average since the relevant $U$ values and the corresponding reference bin span less than three units and $\gamma<1$. Multiplying by the lengths above, the possible $2\times10^{-23}$ change of the harmonic on the common admitted set, and the relative sky error gives a total core charge less than $10^{-16}G^s$. The [smooth quadrature](mean.py) checks $0.95<G^s<1.1$. Adding the disk tail proves the stated disk budget. For the sphere itself the same unit-bin endpoint proof of Stage 49 gives an absolute core error below $10^{-25}G^s$ and the original smaller tail applies. These two estimates justify the common conservative allowance $10^{-11}$ in each integral. Only after these charges do we form a ratio, as described in the [finite-order bounds](results.md).
