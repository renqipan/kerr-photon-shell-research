# A finite-spin bound from physical returns to the spherical time law

## Statement

Consider the unmasked ZAMO sky at $R_o=30$, the source sphere $R_s=10$, both polar signs and the exact physical polar-order band of the [manuscript](../../../manuscript/main.tex). Set $b=2/n$, $\kappa=b^3$, $\tau_{\rm edge}=b^2 L^{3/2}=0.45$, $i=i_*-b^2(8L-4/L^2)/c_i$. Use the finite spherical edge $X=x_e$ and $\ell_e=1/(n\gamma'_e)$. The integration label $x=x_0$ is defined by the **physical** observer potential $\Theta_i(\xi,w)=\Theta_i(x,0)$, with $\xi$ the physical anchor displacement and $w$ the normal width. Use $z=(x-X)/\ell_e$.

Let $F$ be the conditional time CDF for the whole physical order. Let $F_{32}$ be the conditional time CDF obtained by normalizing the following positive law over $0<z\le32$ and both signs. This is the finite spherical law before any Taylor expansion in $x-X$. For $\sigma=\pm1$ use $j_-=0$, $j_+=1$, $j_\sigma-1\le u<j_\sigma$ and set

$$
\begin{aligned}
w(x,u)&=\mathcal A(x)e^{-\gamma(x)[n+u-\sigma d(x)]},\\
\mathrm dM&=\frac{(S_o B_o)(x,0)}{\sqrt{\Theta_i(x,0)}}
             \gamma(x) w(x,u)\,\mathrm dx\,\mathrm du,\\
\mathsf t_{\rm sph}(x,u)&=(n+u-\sigma d(x))\tau(x)-J(x)
                            +P_x(u)-P_x(\sigma d(x)).
\end{aligned}
$$

Here $\mathcal A$ is the two-leg intercept of Eq. (C2), $J(x)=I(x)/x^{3/2}$ from Eq. (39), and the remaining finite functions are given below. The density factors follow Eq. (C4). The [Stage 46 notation](../../stage46/finite_bin_theory.md) applies except that $u$ here is defined from $\log w$ even on the true event.

**Proposition.** For each of the following finite spins the supremum over all real thresholds satisfies $\sup_y |F(y)-F_{32}(y)|<10^{-14}$. The same estimate holds for the deficit $D_t$, the centered variable $Y$ and any common nondegenerate affine change of time. The entries below round the computer-assisted enclosures outward.

| $n$ | $\kappa$ | Core area lower in units of $G_{\rm fe}$ | Near tail upper in units of $G_{\rm fe}$ | Full CDF error upper |
| ---: | ---: | ---: | ---: | ---: |
| 2560 | $4.76837158203125\times10^{-10}$ | 0.81159 | $6.079\times10^{-15}$ | $7.490\times10^{-15}$ |
| 10240 | $7.450580596923828125\times10^{-12}$ | 0.81222 | $2.514\times10^{-15}$ | $3.095\times10^{-15}$ |
| 40960 | $1.16415321826934814453125\times10^{-13}$ | 0.81247 | $1.736\times10^{-15}$ | $2.136\times10^{-15}$ |

The omitted physical tail dominates the bound. This proposition alone gives no estimate for the difference between $F_{32}$ and an asymptotic expansion, or for any numerical quadrature of $F_{32}$. It gives an additive term for such an estimate by the triangle inequality. The restricted spherical law here refers to exact integrals of its defining density.

## Coverage and angular representation

We use the [Stage 21 necessary-width lemmas](../../stage21/quantitative_progress.md), the [Stage 39 radial and far bounds](../../stage39/finite_error.md), and the [Stage 44 guards](../../stage44/edge_certificate.py). The code repeats the visibility, radial, angular and fold guards separately at all three spins. The respective lower anchor floors are $0.004,0.0016,0.00065$. Smaller anchors are invisible even on the global band $0<w\le0.01$. Between the floor and $0.1$ the necessary width bound gives

$$
\epsilon=w/\xi^2<10^{-72},\qquad w<10^{-74}.
$$

Indeed $\kappa^2/\xi^3<64^{-6}$ and $n\sqrt\xi>128$ there. The positive near and far estimates overlap. Every physical event with $\xi<0.09$ has a unique spherical label $X\le x<0.090001$. This follows from $\Theta_x>7$, $|\Theta_w|<10$ and the strict sign change from the spherical edge to $0.090001$ for the level of its potential, allowing equality at the fold. Reversing the argument for a trial width gives a unique physical anchor with $|\xi-x|\le2w$. All compared labels lie more than $2\times10^{-74}$ from the ends of the guarded chart. In particular the core corresponds to $\xi<0.09$. The fold itself has zero area. The physical strip is injective in the two impacts by the fixed-$\ell$ monotonicity argument in the [cap proof](../../stage48/interval_cap.md#analytic-inputs-to-the-classifier).

Write $V=u_+$, $W=-a^2u_-$, $D=W+a^2V$, $m=a^2V/D$, $K=K(m)$ and $E=E(m)$. From the separated polar equation with $\mu=\cos\theta$,

$$
\left(\frac{\mathrm d\mu}{\mathrm d\lambda_{\rm Mino}}\right)^2
=(V-\mu^2)(W+a^2\mu^2).
$$

Starting at the northern turn, $\mu=\sqrt V\operatorname{cn}(\sqrt D\lambda_{\rm Mino}\mid m)$. Thus $T=2K/\sqrt D$ and the phase $v$ measured from that turn has $\mu(v)=\sqrt V\operatorname{cn}(2Kv\mid m)$. The launch displacement is

$$
d=\frac{F(\arcsin S\mid m)}{2K},\qquad
S=\frac{\sin i\sqrt{\Theta_i}}{\sqrt{V(W+a^2\cos^2 i)}}.
$$

Indeed $\Theta_i\sin^2 i=(V-\cos^2 i)(W+a^2\cos^2 i)$. The sign chooses launch phase $\sigma d$. Let $K_c=2(1+x)((1+x)^2+a^2)/x$ at a spherical label. Define the angular rate in phase units by $L(v)=T[a\ell-a^2+a^2 V\operatorname{cn}^2(2Kv\mid m)]$. Its mean $\bar L$ and zero-mean primitive follow from $\operatorname{dn}^2=1-m+m\operatorname{cn}^2$,

$$
\begin{aligned}
\tau(x)&=K_c T+\bar L=T(K_c+a\ell-a^2-W+D E/K),\\
P_x(v)&=\int_0^v[L(t)-\bar L]\mathrm dt
=\sqrt D\,[E(\operatorname{am}(2Kv\mid m)\mid m)-2Ev].
\end{aligned}
$$

The primitive is periodic with period one. At finite width use the same formulas with $T,\ell,q$ at $(\xi,w)$ and the constant radial kernel at $\xi$ on the sphere. Denote these values by $\tau_w,P_w,d_w$. The guard calculations use the equivalent negative parameter $m_-=-a^2V/W$, so $m=m_-/(m_--1)$, and $K(m_-)/\sqrt W=K(m)/\sqrt D$ by the imaginary-modulus transformation.

The interval checks give $1<T<1.4$, $5<W$, $0.4<V<1$, $-0.2<m_-<0$, $1<\ell<3$, $|\partial\ell|<2$, $|\partial(W,V,m_-,T)|<100$ componentwise, with either partial derivative in anchor or width. Thus $0<m<0.2$, $|\partial m|<100$. Along comparisons $\Theta_i$ in $S$ is the **fixed** potential between 0 and 1. Hence $S<0.8$, $|\partial S|<110$. For amplitudes of modulus at most $\pi/2$, $|F_m|,|K_m|<2$ by differentiation under the integral and $1\le F_\chi<2$. This gives $|\partial d|<2000$ with fixed potential. At fixed $|v|\le1/2$ implicit differentiation of $F(\chi\mid m)=2Kv$ gives $|\partial_m\chi|\le4$. Using the period for other $v$ yields

$$
|L|\le7,\quad |\partial L|\le3000,\quad
|P'_x(v)|\le14,\quad |\partial P_x(v)|\le6000 .
$$

The same bounds hold throughout the narrow tube. Also $40<K_c<10^4$ and $|\partial_\xi K_c|<2\times10^7$ by interval evaluation. Consequently $|\tau_w|\le2\times10^4$, $|\partial\tau_w|\le10^9$, and $|d_w-d(x)|\le10^4w$. These estimates avoid differentiating $\sqrt{\Theta_i}$ near zero.

## A narrow bracket in logarithmic width

We give explicit bounds to justify replacing the implicit phase by an affine function of $\log w$. Write $r_c=1+\xi$, $\lambda^2=4r_c(\xi+\kappa^2/\xi^2)$, $B=\lambda^2/\xi$, $k_1=4r_c^{3/2}\xi(1-\kappa^2/\xi^2)$, $d_c=\sqrt{k_1}/\lambda$, and

$$
f(y)=\frac{2\lambda^2 y}{
\lambda\sqrt{\lambda^2+4r_cy+y^2}+\lambda^2+2r_cy},\qquad
\mathcal A(\xi)=4f(10-r_c)f(30-r_c)/d_c^2 .
$$

With $Y_r=(r-r_c)/\xi$ and $p=(r_t-r_c)/\xi$, the radial polynomial divided by $\xi^3$ is

$$
Q(Y_r)=\xi Y_r^4+4r_c Y_r^3+(B+e_2)Y_r^2+e_1Y_r-(k_1/\xi)\epsilon+e_0.
$$

The exact coefficients give $|e_2|\le5\xi\epsilon$, $|e_1|\le5\epsilon$, $|e_0|\le2\xi\epsilon^2$. Also $4\le B<4.5$ and $0.9<d_c<1.2$. The root bracket from Stage 39 is $p=d_c\sqrt\epsilon(1+\delta_p)$, $|\delta_p|\le10\sqrt\epsilon$. Indeed at either trial endpoint the leading quadratic minus constant has magnitude greater than $60\epsilon^{3/2}$ and opposite signs, and all remaining terms together contribute less than $20\epsilon^{3/2}$. The constant and linear coefficients are negative, the higher coefficients positive. This establishes the unique positive accessible root, $p\le2\sqrt\epsilon$ and $\epsilon\le1.3p^2$.

Suppose $\epsilon\le\epsilon_b$, $p_b=2\sqrt{\epsilon_b}<Y_m/2$ and $Y_m<10^{-8}$. Subtracting $Q(p)=0$ and dividing by $B(Y_r^2-p^2)$ on $[p,Y_m]$ gives relative error at most $4Y_r$ from unity. To see this, before division by $B$ the cubic term contributes at most $6.6Y_r$, the quartic at most $0.2Y_r^2$, and the two perturbations at most $0.65Y_r^2+3.25Y_r$. Integrating the inverse square root thus changes the normalized inner lapse by at most $8Y_m$, since $\int_p^{Y_m}Y_r/\sqrt{Y_r^2-p^2}\,\mathrm dY_r\le Y_m$. The quadratic answer $\operatorname{arcosh}(Y_m/p)$ differs from $\log(2Y_m/p)$ by at most $2(p_b/Y_m)^2$.

Beyond $Y_m$ the polynomial differs relatively from the spherical one by at most $4\epsilon_b/Y_m^2$. The normalized spherical outer lapse is $\log[f(R-r_c)/f(\xi Y_m)]$, by differentiating $f$. The explicit quotient yields $f(y)<5\xi$ and $|\log[f(\xi Y_m)/(\xi Y_m)]|\le2Y_m$. Using $|\log(1+\delta_p)|\le20\sqrt{\epsilon_b}$ gives the two-leg bound

$$
\left|\lambda\Lambda-\log(\mathcal A(\xi)/w)\right|
\le2\left[10Y_m+2(p_b/Y_m)^2+
\frac{8\epsilon_b}{Y_m^2}\log(20/Y_m)+20\sqrt{\epsilon_b}\right]
=:\eta .
$$

Use the nominal coordinate $u=\log(\mathcal A(x)/w)/\gamma(x)-n+\sigma d(x)$, with $\gamma(x)=\lambda(x)T(x,0)$. Write $N=\Lambda/T(\xi,w)$, $u_w=N-n+\sigma d_w$. The actual event is $u_w\in[j_\sigma-1,j_\sigma)$. The interval guards yield $0.06<\gamma<1$, $|\partial_\xi\log\lambda|<10^3$ and $|\partial_\xi\log\mathcal A|<5000$. In particular $|\gamma(x)-\lambda(\xi)T(\xi,w)|\le50000 w$. Therefore

$$
\left|N-(n+u-\sigma d(x))\right|
\le(\eta+10^4w+50000w N)/\gamma(x).
$$

For actual events $N\le n+1$. For the nominal unit bin, $|u-\sigma d(x)|\le1$. Its widths are already within the necessary narrow tube, because $\mathcal A(x)/x^2<4(5/0.9)^2$ and the code verifies $400\exp[-(n-1)\gamma_{\min}]<10^{-150}$ with separate lower bounds at each order. The factor 400 covers changing $x^2$ to $\xi^2$ in the denominator, since $|\xi-x|\le2w$ and both labels exceed $0.00065$. Existence of the physical anchor for these trials follows by first bracketing within $2w$ using the absolute width bound. With $(\epsilon_b,Y_m)=(10^{-72},10^{-9})$ the displayed clock bound is below $3\times10^{-8}$. Solving the last inequality gives $N<2n$ for every nominal trial.

For actual events the coarse comparison now also implies

$$
w/\xi^2\le400\exp[-(n-1)\gamma_{\min}
                     +\eta+(10^4+10^5n)10^{-74}]<10^{-150}.
$$

On the union of actual and nominal bins we can consequently use $(\epsilon_b,Y_m)=(10^{-150},10^{-48})$. This gives $\eta<3\times10^{-47}$ and $|u_w-u|<10^{-43}$. The procedure uses no estimate of the derivative of a fitted log lapse.

## Radial residual and physical time

Define $K(r;\ell)=(r^2+a^2)(r^2+a^2-a\ell)/\Delta(r)$ and $y=r-r_c$. For $\ell_c=\ell(\xi,0)$ use the spherical secant

$$
H(\xi,y)=\frac{K_c-K(r_c+y;\ell_c)}{y}
=\frac{K_c(2\xi+y)-(2r_c+y)[r_c^2+a^2+P_c+y(2r_c+y)]}
       {(\xi+y)^2-\kappa^2},\qquad P_c=2r_c(\xi-\kappa^2/\xi).
$$

The spherical residual integrand is $U=H/\sqrt{\lambda^2+y(4r_c+y)}$, so $J(\xi)=\sum_{R=10,30}\int_0^{R-r_c}U\,\mathrm dy$. The derivative checks cover $0\le y\le30$ and the entire near chart with Arb series to first order at interval arguments. They give $|H|<10^{16}$, $|U|<10^{18}$, $|\partial_\xi U|<10^{25}$. Thus $|J'|<10^{27}$ including both moving endpoints.

Compare $\int(K_c-K(r;\ell_c))\,\mathrm d\lambda_{\rm Mino}$ on the finite-width legs with $J(\xi)$. The inner root bound gives $\mathrm d\lambda_{\rm Mino}\le 2\,\mathrm dY_r/(\lambda\sqrt{Y_r^2-p^2})$. The spherical integrand admits the same estimate with factor one and $p=0$. Their combined cost is at most $3\times10^{16}\xi Y_m/\lambda$ per leg since the numerator vanishes linearly. Beyond $Y_m$ use the relative bound on the inverse square root against the integral of $|U|$. Changing $\ell_c$ to the physical impact adds at most $10^{10}w\Lambda$ since $\Delta>4\times10^{-7}$ and $|\ell-\ell_c|<2w$. Moving the spherical residual to $x$ costs at most $2w\times10^{27}$. With $J_w=\int(K_c-K(r;\ell))\,\mathrm d\lambda_{\rm Mino}$ on the physical path, these estimates give

$$
|J_w-J(x)|\le
6\times10^{16}\frac{0.1Y_m}{0.05}
+\frac{8\epsilon_b}{Y_m^2}\,60\times10^{18}
+2.8n\,10^{10}w+2w\times10^{27}.
$$

The exact time is $N\tau_w-J_w+P_w(u_w)-P_w(\sigma d_w)$ since the terminal phase is $n+u_w$ modulo the unit period. With $\Delta_u$ an upper bound on $|u_w-u|$, the errors in the linear and periodic terms are bounded by

$$
\begin{aligned}
2n\cdot3w\,10^9+2\times10^4(\Delta_u+10^4w),\\
2\cdot3w\cdot6000+14(\Delta_u+10^4w).
\end{aligned}
$$

Adding these to the radial bound yields $|\mathsf t-\mathsf t_{\rm sph}|<10^{-28}$ in units of $M$ before any common centering or rescaling.

## From interval endpoints to a uniform CDF bound

In $(x,w)$ the exact sky density is the nominal sky factor times

$$
\frac{(S_oB_o)(\xi,w)/\Theta_x(\xi,w)}{(S_oB_o)(x,0)/\Theta_x(x,0)}.
$$

The potential argument in the regular sky factor is fixed. The interval series check bounds each logarithmic partial of this ratio's numerator by 100, so the relative error is at most $\exp(300w)-1<10^{-68}$. The coordinate change from width to nominal phase has **exact** Jacobian $\gamma(x)w$. It applies even if the actual bin is disconnected.

At fixed $x,\sigma$ the density in $u$ is proportional to $e^{-\gamma u}$. Over the unit bin enlarged by $10^{-43}$ on either side it is below three times its average on the nominal unit bin, since $\gamma<1$. Actual and nominal membership can differ only within $10^{-43}$ of either endpoint. Moreover

$$
\partial_u\mathsf t_{\rm sph}=K_c(x)T(x,0)+L(u)>1 .
$$

Consequently at any time cut the two decisions on the common part disagree on a set of nominal phase length at most $2\times10^{-28}$. The discrepancy for any sign and cut, divided by its nominal **uncut** bin mass at the label, is at most

$$
\alpha=3(4\times10^{-43}+2\times10^{-28})+10^{-68}<10^{-26}.
$$

Here the density correction is needed only on the common part. On the symmetric difference its tiny extra factor is absorbed by the strict bound of three on either density. This estimate holds for the uncut event as well. Integration over the core, summation over the signs and normalization thus cost at most $2\alpha/(1-\alpha)<10^{-25}$ in absolute CDF error. No smoothness of the physical time threshold as a function of width is assumed.

## Independent positive tail charges

For completeness the code repeats the [Stage 39 far-width calculation](../../stage39/certificate.py) over 2910 cells covering $\xi\in[0.09,3]$. It uses the global necessary width $w\le989157765 b^4$. The [Stage 7 sky strip estimate](../../stage7/全壳屏幕极限与尾部控制.md) bounds the entire far area by the square root of the largest necessary far width. Divided by $G_{\rm fe}$ this term is below $6\times10^{-198}$ in all three cases.

In the near strip use $x=X+\ell_e z$ with $z$ itself as the integration variable. The label measure gives $\sqrt{\ell_e}\,\mathrm dz/\sqrt{z\,\Theta_{\rm sec}}$ where $\Theta_{\rm sec}$ is the positive secant of $\Theta_i(x,0)$ from $X$. Sum the two nominal sign widths. After removing $\mathcal A(x)e^{-n\gamma(x)}$ the remaining factor is

$$
[e^{\gamma(1-d)}+e^{\gamma d}]\,(1-e^{-\gamma}).
$$

The bracket lies between $2e^{\gamma/2}$ and $1+e^\gamma$ by convexity. The bin enlargement and contraction just proved cost less than a relative $0.001$, used conservatively here. The code encloses the actual sky factor and label Jacobian on the whole width tube. It integrates $z^{-1/2}$ exactly on each interval and takes the appropriate endpoint for $e^{-n(\gamma-\gamma_e)}$ since $\gamma'>0$. All areas are divided by

$$
G_{\rm fe}=e^{-n\gamma_e}\,2(S_oB_o)_e\mathcal A_e
           \sinh(\gamma_e)\sqrt{\pi\ell_e/\Theta'_e}.
$$

Sixteen cells on $0\le z\le1$ suffice for a positive lower bound on the full physical core. Starting at $z=32$ a geometric subdivision of ratio approximately 1.005 reaches $x\ge0.090001$. Its entire mass and the far mass are charged to the upper tail, allowing overlap. Dividing this charge by the physical core lower bound bounds the omitted probability. Conditioning on the physical core can change any CDF value by at most that probability. Adding the normalized core discrepancy gives the proposition.

## Replay

From the repository root with the [project packages](../../../reproducibility/requirements.txt) installed, run

~~~sh
python3.12 -B research/stage49/tube/certify.py
~~~

[Source](certify.py) · [Interval budgets](results.json). The checks use 264-bit Arb arithmetic with assertions enabled. The derivative cover uses 64 geometric anchor cells and 39 radial subintervals, with first-order coefficients from interval series. The calculation relies on the stated analytic width and sky lemmas and the arithmetic implementation.

## Independent check of the two geometric inputs

A direct comparison over **all** $0<w\le0.01$ supplies a second proof of the necessary near width and of a sufficient far charge. It uses the same impact and sky formulas. The calculation does not use the inherited width bound, the earlier far-root search or the Stage 7 sky estimate. The [separate script](width_check.py) leaves the primary [certificate](results.json) unchanged.

Take $r_c=1+\xi$, $y=r-r_c$, $\lambda^2=4r_c(\xi+\kappa^2/\xi^2)$ and write the exact radial quartic as

$$
\begin{aligned}
\mathcal R(y)&=y^4+4r_c y^3+(\lambda^2-Ew)y^2+w c_1 y+w(c_0+J_0w),\\
E&=\sqrt{r_c}(\xi+4)+w,\qquad J_0=1+(\xi^3-7\xi^2)/4+\kappa^2,\\
c_0&=-4r_c^{3/2}\xi(1-\kappa^2/\xi^2),\qquad
c_1=-2r_c^{3/2}(\xi+2)-2\xi w.
\end{aligned}
$$

On each of the three parameter sets the numerical check first excludes $\xi$ below its floor by visibility. It covers the rest by 512 geometric cells up to $0.1$ and 512 more from $0.09$ to $3$. Throughout, the polynomial at $y=\sqrt w/2$ is negative. Specifically, after division by $w$ the constant $c_0+\lambda^2/4$ is negative, and the coefficient of $\sqrt w$ is bounded above by

$$
(c_1+r_c)/2+0.1\max(0,J_0+1/16-E/4)<0 .
$$

Hence the largest root satisfies $y_t>\sqrt w/2$. For a return it must be inside both endpoints. At this root eliminate $c_1$ using $\mathcal R(y_t)=0$. The first two Taylor coefficients after the zero term satisfy

$$
\begin{aligned}
\frac{\mathcal R'(y_t)}{y_t}
&=3y_t^2+8r_c y_t+\lambda^2-Ew-\frac{w(c_0+J_0w)}{y_t^2}\\
&\ge\lambda^2+4r_c\sqrt w-[E+4\max(0,J_0)]w>\lambda^2,\\
\frac{\mathcal R''(y_t)}2&=6y_t^2+12r_c y_t+\lambda^2-Ew
\ge\lambda^2+6r_c\sqrt w-Ew>\lambda^2.
\end{aligned}
$$

Both final inequalities are checked on the complete cells. The cubic and quartic Taylor coefficients are positive. Thus for $t=y-y_t\ge0$, $\mathcal R\ge\lambda^2 t(t+y_t)$. The two-leg integral is bounded by

$$
\lambda\Lambda
\le2\sum_{R=10,30}\operatorname{asinh}\sqrt{\frac{R-r_c-y_t}{y_t}}
\le-\log w+C,\qquad
C=2\sum_{R=10,30}\log(1+2\sqrt{2(R-1)}).
$$

The last inequality uses $\operatorname{asinh}v\le\log(1+2v)$ for $v\ge0$. Since $T=2K(m)/\sqrt D\ge\pi/\sqrt D$, the lower cell bound $g_{\min}$ on $\pi\lambda/\sqrt D$ gives $w\le\exp[C-(n-1)g_{\min}]$ on the true event. This works even when the accessible turn is not close to the spherical anchor.

For the sky conversion on the far strip the code verifies $|\ell|<7.5$, $0<B_o<100$ and $0<S_o<0.002$ on the visible band. The upper estimate for $S_o$ drops the additional denominator factor at least one. In impact space the area for $w\le W_b$ is at most $300 W_b$. For each fixed $\ell$ the visible $q$ slice has length $v(\ell)$ and the integral of $1/\sqrt{\Theta_i}$ on it is at most $2\sqrt{v(\ell)}$ because $\Theta_i$ is affine in $q$ with unit slope. Cauchy–Schwarz in $\ell$, including both signs, gives $\Omega\le4(0.002)\sqrt{15\cdot300 W_b}<\sqrt{W_b}$.

The [second check](width_check.json) gives the following independent charges.

| $n$ | Near $w/\xi^2$ upper | Far $\Omega/G_{\rm fe}$ upper |
| ---: | ---: | ---: |
| 2560 | $8.291\times10^{-159}$ | $4.996\times10^{-191}$ |
| 10240 | $3.569\times10^{-414}$ | $1.294\times10^{-1073}$ |
| 40960 | $9.912\times10^{-1070}$ | $8.213\times10^{-5037}$ |

The direct near bound already meets the refined clock hypothesis $\epsilon<10^{-150}$ for physical events. The far estimate here is looser than the primary one. Replacing the primary far charge by this bound preserves the three displayed CDF bounds at their stated precision. To repeat the second check run

~~~sh
python3.12 -B research/stage49/tube/width_check.py
~~~

## Numerical control of the intercept

The [intercept test](check_intercept.py) directly integrates the secant $U(\xi,y)$ above in 72-digit arithmetic at the midpoint labels corresponding to $z=0,4,16,32$ for the three orders. It compares with the two-horizon pole formula of the [Taylor implementation](../edge_jets.py). The maximum observed relative discrepancy in $J$ over these twelve tests was below $1.88\times10^{-67}$. This diagnostic can detect an algebraic sign or endpoint error. It supplies no part of the interval bound.

~~~sh
python3.12 -B research/stage49/tube/check_intercept.py
~~~
