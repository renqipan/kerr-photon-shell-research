# Finite time-law bounds on 98,801 consecutive orders

## Theorem

Take an unmasked ZAMO sky at $R_o=30$, a source sphere at $R_s=10$, both signs and the exact exterior-return event of the [manuscript](../../manuscript/main.tex). Vary the order and the two real parameters independently over

$$
n\in\{1200,1201,\ldots,100000\},\qquad
s\in[1.99,2.01],\qquad t=\tau_{\rm edge}\in[0.449,0.451].
$$

Here $b=s/n$, $\kappa=b^3$, $a=\sqrt{1-\kappa^2}$ and $i=i_*-[8(bt)^{2/3}-4b^6/(bt)^{4/3}]/c_i$. The union of spin-parameter intervals is the entire interval $[(1.99/100000)^3,(2.01/1200)^3]$. Indeed $1.99/(n+1)<1.99/n$ and $2.01/(n+1)\ge1.99/n$ throughout. Each order is subject to its own range of $s$.

For each scene use its exact spherical visibility edge $X$, instability $\gamma$, time per half-period $\tau$ and finite two-leg intercept $I_e$. As in [Stage 52](../stage52/window.md) set

$$
\ell_e=1/(n\gamma'_e),\qquad
B_t=-X^{3/2}\tau'_e/\gamma'_e,\qquad
Y=\frac{X^{3/2}(n\tau_e-\mathsf t)-I_e}{B_t}.
$$

Let $F$ be the conditional CDF of $Y$. Use the [signed integral $S$ and normalized positive law $F_+$](../stage46/launch_correction.md) with their finite coefficients, interpreted as exact integrals. The [interval calculation](results/range.json) gives, for every admissible parameter triple,

$$
\sup_y |F(y)-S(y)|<0.877\,n^{-4/3},\qquad
\sup_y |F(y)-F_+(y)|<0.885\,n^{-4/3}.
$$

The bounds also apply to the complementary CDF of arrival time under the same affine conversion. They include the reduction from physical rays. Numerical quadrature of an approximation at any particular threshold requires a further error estimate.

| Example order | Containing slab | Signed error upper | Positive error upper |
| ---: | ---: | ---: | ---: |
| 1200 | $[1200,1212]$ | $6.783\times10^{-5}$ | $6.846\times10^{-5}$ |
| 2560 | $[2536,2568]$ | $2.392\times10^{-5}$ | $2.392\times10^{-5}$ |
| 10240 | $[10186,10348]$ | $3.614\times10^{-6}$ | $3.583\times10^{-6}$ |
| 40960 | $[40656,41387]$ | $5.651\times10^{-7}$ | $5.605\times10^{-7}$ |
| 100000 | $[99160,100000]$ | $1.552\times10^{-7}$ | $1.565\times10^{-7}$ |

Each example uses the bound for its entire slab. For the three previously isolated orders the separate [Stage 52 estimates](../stage52/window.md) remain sharper. The theorem provides no claim outside the specified rectangle or above $100000$. In particular a constant of this form cannot persist as $t\to0$, by the [nonuniform limit](small_tau.md).

## 1. The order cover

The [driver](certify_range.py) covers the closed real range by 302 slabs $[n_0,n_1]$ with exactly shared endpoints. Starting at $1200$ it advances by $\lfloor jn_0/1000\rfloor$, clipped at $100000$. Use $j=10,13,16,18$ on the successive ranges split at $2000,4000,25000$, taking the larger step at a split. Only the integer orders have the physical interpretation of a number of turns. The inequalities on a slab hold at every such order without interpolating any computed value from neighboring orders. The integer-period identity for the angular primitive is applied first. The remaining expressions are bounded with $n$ and $1/n$ on enclosing real intervals.

Within a slab enclose $b$ by $[1.99/n_1,2.01/n_0]$. Both angular derivatives have fixed sign as in the [rectangle proof](../stage52/tube/box.md). At the two extreme inclinations solve $\Theta_i(X,0)=0$ by six interval Newton steps, retaining the full spin interval in each solve. The initial lower and upper brackets use $0.9$ times the minimum and $1.1$ times the maximum of $(bt)^{2/3}$. Check opposite endpoint signs, $\partial_i\Theta_i>12$ and $\partial_x\Theta_i>7$. This covers $X$ for every admissible scene. The [coefficient code](bands.py) uses the resulting interval and the full spin interval in all subsequent Taylor arithmetic.

## 2. Physical returns and the $z=32$ truncation

The [geometric calculation](physical.py) rechecks the inputs of the [physical reduction](../stage49/tube/reduction.md). In this section $\xi$ is the physical anchor and $x$ is its spherical fold label at equal observer potential. On each slab put $\xi_0=0.99\inf X$. The explicitly checked visibility upper bound

$$
\frac{(3+8\xi_0+6\xi_0^2)(1+0.01\xi_0/2)^2}{a^2}
+a^2\cos^2i-(2-\xi_0^2)^2\cot^2i<0
$$

excludes all anchors below this floor for $0<w\le0.01$. The direct quartic comparison of [Stage 49](../stage49/tube/reduction.md#independent-check-of-the-two-geometric-inputs) runs on 512 geometric intervals from the floor to $0.1$, and 512 more from $0.09$ to $3$. Its necessary width uses $n_0-1$ as the lower lapse count. On every near event it gives $w/\xi^2<1.647\times10^{-103}$. The far sky includes both signs and has area at most $\sqrt{W_f}$, where $W_f$ is the slab's necessary far width.

The main new geometric issue is that the old lower bound on $\xi$ and upper bound on $n$ no longer suffice. The code uses 96 geometric anchor intervals up to $0.1$ and 39 subintervals for the two-leg kernel. All the following checks are repeated on every slab, using $w\le10^{-74}$ for the narrow chart.

* $\xi_0>0.000426$, $\kappa^2/\xi_0^3<10^{-8}$, $\xi^2-\kappa^2>10^{-7}$, $\lambda>0.04$, $0.04<\lambda T<1$ and $\gamma'>0$. The radial root guards $0.9<d_c<1.2$ and $\lambda^2/\xi<4.5$ hold throughout.
* The two visibility derivatives satisfy $\Theta_x>7$ and $|\Theta_w|<10$. This gives the same inverse fold and $|\xi-x|\le2w$. The regular sky ratio has both logarithmic partial derivatives below 100 in modulus. The half-period, angular factors, complementary sine and first partial derivatives satisfy the bounds in [Stage 49](../stage49/tube/reduction.md#coverage-and-angular-representation).
* $|\partial_\xi\log\lambda|<2000$, $|\partial_\xi\log\mathcal A|<6000$, $40<K_c<10^4$, $|K_c'|<3\times10^7$. In the [radial time estimate](../stage49/tube/reduction.md#radial-residual-and-physical-time) the subtracted secant, the spherical integrand and its anchor derivative have moduli below $10^{16}$, $10^{18}$ and $10^{25}$ respectively. The impact term still costs at most $10^{10}w\Lambda$ because $(30^2+a^2)/10^{-7}<10^{10}$ and $|\ell_w|=\sqrt{1+\xi}(2-\xi)/(2a)\le1$ on this chart. The last inequality follows by squaring and using $3\xi^2-\xi^3>4\kappa^2$ from the floor bound.

These bounds give $|\gamma(x)-\lambda(\xi)T(\xi,w)|\le50000w$ and $|\log\mathcal A(x)-\log\mathcal A(\xi)|\le12000w$. The nominal unit bin has widths in the same chart since $\mathcal A(x)/x^2<4(5/0.9)^2$ and $400e^{-(n_0-1)\inf\gamma}<10^{-100}$. The factor 400 covers the label change to $\xi$ even at the new floor. Using the coarse clock bound of Stage 49 with $(\epsilon_b,Y_m)=(10^{-72},10^{-9})$ gives $N=\Lambda/T<2n$ for nominal trials. The inequality after division by $n$ is worst at $n_0$. For actual events $N\le n+1$.

For both bins the refined clock estimate uses $(10^{-100},10^{-33})$ and gives $\eta<2\times10^{-31}$. Apply the upper order $n_1$ in all drift terms, in particular

$$
\Delta_u=\frac{\eta+(10^5n_1+12000)10^{-74}}{\inf\gamma}+10^4\,10^{-74}
<10^{-28}.
$$

The two-leg and angular comparison of Stage 49 with these new constants gives absolute unscaled time drift $\Delta_t<10^{-13}$. The nominal time slope exceeds one. Thus the relative unnormalized discrepancy at any cut is at most $\alpha=3(4\Delta_u+2\Delta_t)+10^{-68}$ by the endpoint-strip argument. After normalization the cost is at most $2\alpha/(1-\alpha)$.

For the tail let $z=(x-X)/\ell_e$ and $E(z)=n[\gamma(x)-\gamma(X)]$. Use the [factored derivative ratio](../stage52/tube/box.md) on 32 unit intervals to enclose the increments from $E(0)=0$. Write $G_{\rm fe}=N_e e^{-n\gamma_e}$. In units of $G_{\rm fe}$ the physical label density lies between the two expressions $C_\pm(z)e^{-E(z)}/\sqrt z$ from [Stage 52](../stage52/tube/reduction.md#3-integrating-correlated-exponents-and-the-positive-tail), using the regular geometric factors at enclosed physical anchors. The sign-sum factors use $0.999\cdot2e^{\gamma/2}$ and $1.001(1+e^\gamma)$ respectively. A positive core lower bound is $2\inf_{[0,1]}C_-\,e^{-\sup E(1)}$.

On the near chart one has $E'(z)\ge m=\inf\gamma'/\sup\gamma'_e$. For a tail cell $[a,b]$ starting at $a\ge32$, use the upper charge

$$
\frac{\sup C_+}{m\sqrt a}\,\exp[-\inf E(32)-m(a-32)] .
$$

It integrates the scalar exponential bound through infinity after taking the supremum on the cell. Increase the integer label by $\lfloor a/4\rfloor$ on each step until $X+\ell_e a>0.090001$ for the entire slab. Only labels $x\le0.090001$ are required to cover the anchors $\xi\le0.09$, so intersecting the cell's radius with that range is valid. The far charge uses $\sqrt{W_f}\exp(n_1\sup\gamma_e)/\inf N_e$.

Across the 302 slabs, $E(32)>30.15$, $m>0.0595$, the core is above $0.3688$, and the near and far charges are below $7.430\times10^{-14}$ and $4.602\times10^{-58}$ respectively in the stated units. Adding the normalized endpoint discrepancy to the omitted fraction **within each slab** yields physical-to-spherical CDF error below $7.768\times10^{-13}$.

## 3. Cancelling the order dependence before evaluating intervals

Write $v=1/n$, $L_0=1/\gamma'_e$, $D_0=L_0/X$ and $c=X^{3/2}/B_t$. Then $\ell_e=vL_0$, $\delta=vD_0$ and $c=-1/(\tau'_e L_0)$. For any radial function $H$, denote by $H_i=H^{(i)}(X)L_0^i/i!$ its coefficients on the order-independent scale $L_0$. Use $g_i$ for $\gamma$, $J_i$ for $J(x)=I(x)/x^{3/2}$ and $p_i$ for the logarithmic sky prefactor in [Stage 52](../stage52/window.md#3-a-taylor-polynomial-in-each-of-two-variables). At each fixed $X$ the observer angle is held fixed under radial differentiation.

For the Stage 49 transport $q=z(f+uk)$ define

$$
a_i=-c\tau_{i+1},\quad b_i=cJ_{i+1},\quad
\bar f_i=a_i+v b_i,\quad
\bar F_i=(i+1)\bar f_i,\quad \bar G_i=(i+1)a_i.
$$

The actual coefficients of $f,k,(zf)'$ and $(zk)'$ are $v^i\bar f_i$, $v^{i+1}a_i$, $v^i\bar F_i$ and $v^{i+1}\bar G_i$. In particular $a_0=g_1=1$ identically. Independent interval evaluation of the nearly equal leading terms would give a spurious uncertainty comparable to the relative order width.

Let $U=a/\bar f$, $V=\bar G/\bar F$ be formal series. Write $[\,\cdot\,]_i$ for their coefficient of order $i$ and take negative indices as zero. For $i\ge1$ the [log-density residuals](../stage49/uniform_bound.md#2-enclosing-the-density-defect-before-normalization) have coefficients

$$
\begin{aligned}
(R_0)_i={}&v^i\left(p_i+b_{i-1}+\tfrac12[\log\bar f]_i-[\log\bar F]_i-D_0\bar f_{i-1}\right)\\
 &+v^{i-1}\left(a_{i-1}-g_i+\tfrac34D_0[\bar f^2]_{i-2}\right),\\
(R_1)_i={}&v^{i+1}\left(U_i/2-V_i-D_0a_{i-1}\right)
  +v^i\left(a_{i-1}-g_i+\tfrac32D_0[a\bar f]_{i-2}\right).
\end{aligned}
$$

These identities follow by inserting the factored coefficients in $q_0=zf$ and its square. Subtract the harmless constant $R_0(0)$ and retain $R_1(0)=v(U_0/2-V_0+AD_0/2)$. Factoring is performed before bounding the two series in the edge parameter. It cancels the exact first-order identities throughout each box.

The paired horizon poles, fixed-angle sky derivatives and Taylor translation follow [Stage 52](../stage52/window.md). We keep the polynomial through degree six in $X-X_c$ and the degree-seven remainder from the full interval. The radial polynomial goes through degree 13 in $z$. The independent order-14 derivative enclosure uses 24 closed radial subintervals. The full interval of $v$ is present in every stage of coefficient formation and the full $n$ interval in the direct radial remainder. Taylor differentiation in $X$ holds $v$ and spin fixed. The product cover includes the actual correlated parameters.

## 4. Uniform comparison and replay

The [Stage 52 comparison](../stage52/window.py) uses these polynomials on 384 intervals in $\sqrt z$ and six phase intervals per sign. It verifies $\partial_z q>0.624$ and $q(32,u)>25.088$ everywhere. The [Stage 49 density defects, time displacement and expansion bounds](../stage49/uniform_bound.md) apply on each cell for every threshold, with the omitted polynomial tail included. For each law add the physical reduction on the same slab and multiply the sum by $n_1^{4/3}$. The maxima of the two columns are below $0.876431$ and $0.884648$.

With the [pinned packages](../../reproducibility/requirements.txt), the following commands check the [archived ledger](results/bands.json.gz), recombine the individual charges, and repeat the full 264-bit Arb calculation with two workers. Omit the final flag to regenerate the ledger.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage57/certify_range.py --ledger
python3.12 -B research/stage57/check_range.py
python3.12 -B research/stage57/certify_range.py --workers 2 --check
~~~

The [regression check](check_range.py) also compares 75 point scenes in the five illustrative slabs with the original separate-pole and direct divided-difference calculations. These checks diagnose mistakes in the algebra and the interval implementation. The continuous estimates rely on the analytic bounds and the full slab arithmetic.
