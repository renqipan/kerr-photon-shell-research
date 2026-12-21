# Uniform arrival-time bounds on continuous spin and inclination windows

## Result

At each of $n=2560,10240,40960$ let $s$ and $t=\tau_{\rm edge}$ vary independently in the closed rectangle

$$
\mathcal B=[1.99,2.01]\times[0.449,0.451],\qquad
b=s/n,\qquad \kappa=b^3,\qquad
i=i_*-\frac{8(bt)^{2/3}-4b^6/(bt)^{4/3}}{c_i}.
$$

Use the unmasked ZAMO sky at $30M$, source sphere at $10M$, both polar signs and the exact exterior return of the [finite-spin theorem](../stage49/uniform_bound.md). For each individual scene use its finite visibility edge $X$, half-period time $\tau_e$, intercept $I_e$ and scale $B_t$. Let $F$ denote the conditional CDF of $Y=[X^{3/2}(n\tau_e-\mathsf t)-I_e]/B_t$. Write $S$ for the [signed phase integral](../stage46/launch_correction.md) and $F_+$ for its normalized positive completion. The following inequalities hold simultaneously for all parameters in the rectangle and **all real thresholds**.

$$
\sup_{(s,t)\in\mathcal B}\ \sup_{y\in\mathbb R}
\max\{|F(y)-S(y)|,\ |F(y)-F_+(y)|\}<0.693\,n^{-4/3}.
$$

The separate upper bounds below are rounded outwards. The last two columns give a second calculation restricted to $s=2$ with the same continuous inclination parameter. There the common bound is $0.665\,n^{-4/3}$.

| $n$ | Rectangle, signed | Rectangle, positive | $s=2$, signed | $s=2$, positive |
| ---: | ---: | ---: | ---: | ---: |
| 2560 | $1.977\times10^{-5}$ | $1.913\times10^{-5}$ | $1.899\times10^{-5}$ | $1.861\times10^{-5}$ |
| 10240 | $2.904\times10^{-6}$ | $2.913\times10^{-6}$ | $2.828\times10^{-6}$ | $2.854\times10^{-6}$ |
| 40960 | $4.445\times10^{-7}$ | $4.538\times10^{-7}$ | $4.349\times10^{-7}$ | $4.459\times10^{-7}$ |

The [rectangle ledger](results/box.json) and [fixed-$s$ ledger](results/window.json) include the density, normalization, time-map, tail and signed expansion charges. For example, in the first row on the rectangle the signed density costs less than $1.598\times10^{-5}$, the time map less than $3.050\times10^{-6}$ and the final expansion less than $7.397\times10^{-7}$. The physical reduction adds $10^{-14}$. Density remains the largest contribution. The smaller bound on the $s=2$ slice than in the earlier single-point run is possible because the new calculation uses finer radial and angular cells.

Each order covers a continuum of spins $\kappa\in[(1.99/n)^3,(2.01/n)^3]$. No interpolation in order is used. These three windows leave gaps between spin ranges. The estimates concern the defining integrals of the two approximations. A numerical implementation of either CDF must account for its own quadrature. The [separate onset calculation](scaling.md) includes that error at two thresholds and also bounds the uncorrected Gamma approximation globally.

## 1. Physical event and common moving edge

The [physical reduction on the rectangle](tube/box.md) and [its fixed-$s$ counterpart](tube/reduction.md) enclose the difference between $F$ and the normalized finite spherical model cut off at $0<z=(x-X)/\ell_e\le32$ by $10^{-14}$. Here $x$ is the fold label and $\ell_e=1/(n\gamma'_e)$. The proof includes changes of order-bin and time-threshold decisions, the geometric density and the omitted physical return area. It uses a whole interval of inclinations at each order. Interval Newton applied at the two bounding angles with the full spin interval encloses all roots $X$ in the joint calculation.

The main obstacle after this reduction is that several differences involve *the same* $X$. In particular $q_z(0,u)$ is close to one, and a first-order density term cancels against the transported lapse. Independent interval evaluations of the two large terms can lose the small residual. The [parameter calculation](parameter.py) retains powers of $X-X_c$ in each coefficient of a radial Taylor polynomial until the cancellation has taken place. It also pairs the two horizon poles analytically before varying the spin.

## 2. Pairing the two radial poles

Use the [exact radial intercept formula](../stage49/uniform_bound.md#3-finite-radial-intercept-and-validated-taylor-arithmetic) with $r=1+x$, $\lambda^2=4r(x+\kappa^2/x^2)$, $U(y)=\sqrt{\lambda^2+4ry+y^2}$ and $s_R=U(R-r)-(R-r)$. For either horizon $\eta=\pm\kappa$ the positive square root in that formula obeys

$$
D_\eta=x+\frac{x+2}{x}\eta,\qquad
(x-\eta)D_\eta=2(1+\eta)-a\ell_c,\qquad
\frac{p_\eta}{(x-\eta)D_\eta}=\frac{1+\eta}{\eta}.
$$

The first identity follows by squaring and checking $x^2>(x+2)\kappa$. The second uses the spherical impact. For $v=s_R,\lambda$ write

$$
l_v=-\frac{2}{x(v-2x)},\qquad
r_v=\frac{2(1+x)}{xv},\qquad
H_\kappa(w)=\frac{\operatorname{artanh}(\kappa w)}{\kappa}.
$$

Then the **sum** of the two horizon terms on one radial leg is $P(s_R)-P(\lambda)$, where

$$
P(v)=2\log\frac{v-2x}{v}
 +\log\frac{1-\kappa^2 l_v^2}{1-\kappa^2 r_v^2}
 +2\big[H_\kappa(l_v)-H_\kappa(r_v)\big].
$$

Indeed the logarithm at each horizon is the difference at the two endpoints of $\log[(v-2x)(1+\eta l_v)/(v(1+\eta r_v))]$. Taking its even and odd parts gives the formula. In the interval code $v>2x>0$ and $0\le u=\kappa^2w^2<10^{-3}$. The constant Taylor coefficient of $H_\kappa$ is enclosed by

$$
w\left[\sum_{j=0}^5\frac{u^j}{2j+1}
  +\left[0,\frac{u^6}{13(1-u)}\right]\right].
$$

All higher coefficients follow by series integration of $w'/(1-\kappa^2w^2)$ at fixed spin. Thus the numerical proof never divides a small difference of two interval logarithms by the uncertain $\kappa$.

## 3. A Taylor polynomial in each of two variables

Take $X_c$ to be the midpoint of the certified edge interval. Let $f$ be a function of radius and fixed spin, and set $f_i(X)=f^{(i)}(X)/i!$. The coefficient of degree $j$ in the expansion of $f_i$ in $X-X_c$ is

$$
\binom{i+j}{i}f_{i+j}(X_c).
$$

Evaluating the same expression over the whole interval bounds the order-$j$ derivative divided by $j!$ throughout it. Multiplication of the resulting series by $\ell_e(X)^i$ gives the coefficient of $z^i$ for $x=X+\ell_e(X)z$. All series use interval spin throughout. Derivatives in $X$ hold spin fixed, which suffices on a product enclosure containing every physical pair $(X,\kappa)$.

The sky prefactor also depends on the observer angle. At the edge, $\cos^2 i=2q_c/(H+\sqrt{H^2+4a^2q_c})$ with $H=q_c+\ell_c^2-a^2$. This value varies as a series in $X$, while it is held fixed in every radial derivative in $z$. In the notation of the [sky implementation](../stage39/certificate.py), discard additive constants independent of the radial argument from the logarithmic prefactor and use

$$
\begin{aligned}
L={}&\log[\mathcal A\gamma(\ell_w q_x-\ell_xq_w)]+\log N
  -\tfrac12\log\mathcal R_o\\
 &-\tfrac32\log(\mathcal R_o+C^2\ell_c^2+\Delta_o\Theta_i)
  -\tfrac12\log\Theta_{\rm sec}.
\end{aligned}
$$

Here $\Theta_i(X,0)=0$ identically and $\Theta_{\rm sec}=\Theta_i(x,0)/(x-X)$. Dropping the zero constant of the potential requires one extra radial coefficient for this secant. For $l=\log f$, the positive degree recurrence $l_i=(f_i-\sum_{j=1}^{i-1}j l_j f_{i-j}/i)/f_0$ follows from $f'=fl'$. Series division gives the other two ratios in the log density.

Use the transported radial coordinate of [Stage 49](../stage49/uniform_bound.md#1-from-the-physical-event-to-a-finite-change-of-radial-label),

$$
q=z(f+uk),\qquad q_z=F_0+uK_1,\qquad
q=c\{(n+u)[\tau_e-\tau(x)]+J(x)-J(X)\},\qquad
c=X^{3/2}/B_t .
$$

Compute the six functions $f,k,F_0,K_1,R_0-R_0(0),R_1$ of that proof. For each radial coefficient through degree 13 evaluate a polynomial through degree 5 in $X-X_c$ plus the degree-6 Lagrange term. Intersect it with direct interval evaluation. For the radial remainder evaluate a separate enclosure of the degree-14 coefficient over $z\in[0,32]$ and the entire parameter box. This last calculation uses 96 overlapping or adjacent closed radial intervals and the integral divided-difference identity of Stage 49. Only positive-degree coefficients of the two residuals enter there, so subtracting constants independent of $z$ has no effect. The resulting polynomial is valid at every radius and parameter in the box, without extrapolating a bound at $X_c$.

## 4. Uniform density and threshold errors

The [integration code](window.py) uses the normalization identity, positive and negative density defects, time-map bound and analytic signed expansion of [Stage 49, Sections 2–5](../stage49/uniform_bound.md). The box checks give $q_z>0.74$ on the entire core and $q(32,u)>27.5$ for every phase. The polynomial tail majorant applies above the lower bound on this cutoff.

The launch displacement $d$ vanishes at $z=0$. Set $\rho=d/(d_0\sqrt{\ell_e z})$ with its continuous endpoint and $\varepsilon=A d_0\sqrt{\ell_e}$, where $A=c\tau_e$. Bound $\rho$ by the incomplete elliptic integral in the sine coordinate as in Stage 49. Two useful identities for avoiding repeated independent edge evaluations are

$$
\begin{aligned}
\frac{\gamma(x)d}{2\varepsilon\sqrt z}
 &=\rho\,\frac{\gamma_e}{2A}
    \left[1+\frac{\ell_e z}{\gamma_e}\int_0^1\gamma'(X+\ell_e zv)\,\mathrm dv\right],\\
\frac{c[\tau(x)d+P_x(d)]}{\varepsilon\sqrt z}
 &=\rho\left[1-\frac{zk}{A}+\frac{P_x(d)}{d\tau_e}\right].
\end{aligned}
$$

Compute $\gamma_e/(2A)$ in the parameter series. The second identity uses $zk=c(\tau_e-\tau(x))$. Enclose the residual $P_x(d)/d$ by its polar derivative range from the launch to $d$. The signed mass uses the monotonicity of $\coth\gamma-1/\gamma$, whose derivative is positive since $\sinh\gamma>\gamma>0$.

The calculation uses 1536 intervals in $\sqrt z$ and 16 intervals per polar sign. For $u\in[l,r]$ the exact phase mass is $e^{-\gamma_e(l+r)/2}\sinh[\gamma_e(r-l)/2]/\sinh\gamma_e$. Every cell uses a positive upper enclosure of this mass and the enclosing radial Gamma mass. Both directions of a signed threshold change are charged when the signed density can change sign. We add the physical reduction only after comparing normalized distributions. The supremum is taken analytically before summing bounds, so no grid of time thresholds enters the certificate.

## Replay

Run from the repository root in the [pinned environment](../../reproducibility/requirements.txt) with assertions enabled. The two tube programs independently rebuild the geometric and time bounds. The next two commands rebuild the density and time-map budgets with 264-bit Arb. The final two evaluate the onset intervals and check every printed upper bound. The [geometry regression](tube/check_box.py) compares the paired-pole and translated coefficient formulas with the earlier fixed-spin implementation.

~~~sh
python3.12 -B research/stage52/tube/window_tube.py --check
python3.12 -B research/stage52/tube/box_tube.py --check
python3.12 -B research/stage52/tube/check_box.py
python3.12 -B research/stage52/window.py
python3.12 -B research/stage52/window.py --box
python3.12 -B research/stage52/scaling.py
python3.12 -B research/stage52/check.py
~~~

The last command alone checks the archived budgets and the earlier central values. A full replay recomputes the bounds. Both window runs and the onset calculation accept an alternate output file, and the onset calculation accepts an alternate joint budget via --box.
