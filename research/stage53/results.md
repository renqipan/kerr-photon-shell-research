# Quadratic disk corrections and the measured phase exponent

The [second-order calculation](second_correction.md) explains why the half-transmitting inner disk has a shallow minimum in its second harmonic. Most of the quadratic correction to its magnitude comes from moving the boundary of the blocked interval. A [separate estimate](window_term.md) bounds the oscillatory contribution of the longitude window at $O(h^{7/2})$ on these fixed annuli. The time–azimuth gap and sign weights determine the leading phase drift. The five-order phase fits are also sensitive to the sampled endpoint.

![Movement of the blocking boundary and sensitivity of the second harmonic phase](figures/second.png)

At left, the open circles are finite cycle averages at eight orders. The square is the limiting magnitude. At right, circles show the original paired estimates minus the finite cycle means. Diamonds show a separate ensemble at the final order, offset horizontally for readability. Half-widths are marginal 95% jackknife diagnostics. The half and transparent estimates in each ensemble use the same rays.

## Predictions from the radial integral

We retain the [Stage 50 design](../stage50/convergence.md) with $s=2$, $\tau_{\rm edge}=0.45$, observer radius $30M$, reference radius $10M$, unit radial weight and a rectangular source longitude window of half-width $0.30$ centered at $0.70$ rad. The radius intervals in units of $M$ are $[1.24,10]$, $[3,18]$ and $[9.5,10.5]$ for the inner, broad and narrow annuli. The quantities describe geometric image areas in one polar order. They contain no emission spectrum or redshift factors.

Use $h=\sqrt{x_e}$ from the finite visibility root. With $\phi_m=\arg(c_m/c_{m,*})$, define

$$
|c_m|=|c_{m,*}|+M_1 h + M_2 h^2+O(h^3),
\qquad
\phi_m=P_1h+P_2h^2+O(h^3).
$$

The [coefficients](results/coefficients.json) use only one-dimensional integrals. The columns $D_M,D_P$ are the divided differences $(|c_m|-|c_{m,*}|-M_1h)/h^2$ and $(\phi_m-P_1h)/h^2$ from [smooth finite geometry](results/smooth.json) at $n=671088640$, the largest auxiliary order. The comparison tests convergence toward each second-order coefficient without fitting it.

| Disk | $\mathcal T$ | $m$ | $M_1$ | $M_2$ | $D_M$ | $P_1$ | $P_2$ | $D_P$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Inner | 1 | 1 | $-0.253929$ | 0.210384 | 0.210054 | $-5.729234$ | 1.577459 | 1.577647 |
| Inner | 1 | 2 | $-0.154221$ | 0.172918 | 0.172658 | $-12.719120$ | 3.828182 | 3.826766 |
| Inner | 1/2 | 1 | $-0.174118$ | 0.558052 | 0.557740 | $-5.811412$ | 0.113022 | 0.111159 |
| Inner | 1/2 | 2 | $-0.127392$ | 0.913164 | 0.913599 | $-12.633616$ | 3.169511 | 3.165462 |
| Broad | 1 | 1 | $-0.055528$ | $-0.073642$ | $-0.073676$ | $-6.099324$ | 1.249044 | 1.248701 |
| Broad | 1 | 2 | $-0.027276$ | $-0.043354$ | $-0.043363$ | $-13.167686$ | 2.682479 | 2.680256 |
| Narrow | 1 | 1 | $-3.29\times10^{-6}$ | $-0.289785$ | $-0.289786$ | $-6.227765$ | 1.134236 | 1.133782 |
| Narrow | 1 | 2 | $-6.94\times10^{-6}$ | $-0.283619$ | $-0.283619$ | $-13.276123$ | 2.268472 | 2.266128 |

The inner transmission jump moves by $3.104265h^2+O(h^4)$ in $\mathcal Y$ at the fold. For $\mathcal T=1/2$ its contributions to $M_2$ are $0.475306$ and $0.754748$ for $m=1,2$. The corresponding $P_2$ contributions are $-1.476222$ and $-0.520204$. At $m=2$ the quadratic magnitude with the moving boundary has its minimum at $h\simeq0.06975$, or $n\simeq2650$ using the leading conversion. The frozen-boundary polynomial would have no minimum over the studied range.

| $n$ | Half $\lvert c_2\rvert$ linear | Quadratic, fixed boundary | Quadratic, moving boundary | Cycle mean |
| ---: | ---: | ---: | ---: | ---: |
| 640 | 0.215718 | 0.217709 | 0.227195 | 0.227263 |
| 2560 | 0.221006 | 0.221796 | 0.225557 | 0.225641 |
| 10240 | 0.224335 | 0.224648 | 0.226140 | 0.226168 |
| 40960 | 0.226431 | 0.226556 | 0.227148 | 0.227155 |
| 163840 | 0.227752 | 0.227801 | 0.228036 | 0.228038 |

The largest discrepancy in that magnitude against the cycle mean falls from $0.01155$ to $0.000085$ or less. Higher truncation order does not always improve a particular low-order prediction. In the half-transmission first phase the small positive $P_2$ competes with the remaining terms. Its largest error grows from $0.00044$ to $0.00186$ rad. The narrow disk also illustrates a limitation of magnitude fits. Its near-zero $M_1$ leaves $M_2 h^2$ larger than $M_1 h$ at every tested order.

## Where the measured exponent changes

Use the unweighted least-squares slope of $\log|\phi_m|$ against $\log n$, with sign reversed. The first four estimates in each row use the same five orders from 640 through 163840. The last column uses only the smooth auxiliary calculation at $2621440$, $41943040$ and $671088640$. The exact finite $h$ leads to a small departure of the linear model itself from $1/3$.

| Disk | $\mathcal T$ | $m$ | Linear | Quadratic | Cycle mean | Paired sample | Late cycle mean |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Inner | 1 | 1 | 0.333442 | 0.328764 | 0.328716 | $0.32633\pm0.00658$ | 0.333040 |
| Inner | 1 | 2 | 0.333442 | 0.328320 | 0.328560 | $0.31576\pm0.00733$ | 0.333014 |
| Inner | 1/2 | 1 | 0.333442 | 0.333117 | 0.333594 | $0.33016\pm0.00466$ | 0.333316 |
| Inner | 1/2 | 2 | 0.333442 | 0.329186 | 0.330543 | $0.31868\pm0.00756$ | 0.333069 |
| Broad | 1 | 1 | 0.333442 | 0.329978 | 0.330088 | $0.34460\pm0.04454$ | 0.333116 |
| Broad | 1 | 2 | 0.333442 | 0.329996 | 0.330333 | $0.34016\pm0.06334$ | 0.333118 |
| Narrow | 1 | 1 | 0.333442 | 0.330366 | 0.330506 | $0.32553\pm0.01112$ | 0.333141 |
| Narrow | 1 | 2 | 0.333442 | 0.330558 | 0.330907 | $0.32315\pm0.01379$ | 0.333153 |

The inner $m=2$ values $P_1<0$ and $P_2>0$ reduce the absolute phase offset more strongly at the lower orders. This contribution explains a shift of roughly $-0.0051$ or $-0.0043$ in the effective exponent. Both paired samples lie lower still. The [order-by-order decomposition](results/comparison.json) uses $x_j=\log n_j$ and $w_j=(x_j-\bar x)/\sum_i(x_i-\bar x)^2$,

$$
\alpha_{\rm paired}-\alpha_{\rm smooth}
=-\sum_j w_j\log|\phi_{j,{\rm paired}}/\phi_{j,{\rm smooth}}|.
$$

For $m=2$ the final order contributes $-0.012054$ of the total $-0.012800$ at full transmission, and $-0.011786$ of $-0.011868$ at half transmission. The final paired phases are $-0.24269\pm0.01269$ and $-0.24085\pm0.01265$ rad. The cycle means give $-0.22324$ and $-0.22195$. A separate higher-resolution sample gave $-0.22629\pm0.01409$ and $-0.22372\pm0.01182$. The [sensitivity study](holdout_slope.md) recomputes the exponent using only that change. It was performed after inspecting the paired data and remains separate from the table.

The tabulated samples come from Stage 50 with 12 scrambles at power 18 for the inner case, eight at power 16 for the refined broad case, and eight at power 14 for the narrow case. One whole scramble is deleted in each jackknife replicate. The half-widths use marginal Student multipliers. They do not cover simultaneous tests or common numerical errors. These samples alone neither resolve the theoretical quadratic coefficient nor identify the cause of the last-point discrepancy.

## Window check at finite order

The [direct masked integration](window.py) computes both signs and transmissions in the inner annulus. The split in $u=\sqrt z$ follows each crossing of either window edge at both radial rims and at the moving transmission jump. The tiny interval $0\le u\le0.01$ instead uses 32 uniform panels to accommodate possible nonmonotonicity near the fold. For each $u$ node the $\mathcal Y$ integration uses the phase itself as coordinate and treats every admitted segment separately. This deterministic calculation uses the spherical log-width map and the extremal closed radial residuals, as in the [separate Stage 50 sample](../stage50/convergence.md). It retains finite spin in the geometry, polar terms, blocking transition, sky and log-width prefactors. The last radial Jacobian also uses its extremal expression.

The table gives maxima over both transmissions and modes $m=0,1,2$ for $Q$, or $m=1,2$ for $c$. Here $\delta Q=Q-\overline Q$ is the directly masked integral minus the smooth cycle mean. The two errors subtract the [leading corner formula](fresnel.py) and the [finite-radius proxy](fold_proxy.py), respectively, from that difference.

| $n$ | $\max\lvert\delta Q\rvert$ | Leading corner error | Finite-radius proxy error | $\max\lvert c-\bar c\rvert$ |
| ---: | ---: | ---: | ---: | ---: |
| 640 | $1.231\times10^{-5}$ | $1.452\times10^{-5}$ | $3.715\times10^{-7}$ | $1.033\times10^{-4}$ |
| 2560 | $1.194\times10^{-6}$ | $1.850\times10^{-6}$ | $3.092\times10^{-8}$ | $1.924\times10^{-5}$ |

The leading corner approximation alone increases the observed error at both low orders. Retaining the radial dependence in the finite-radius proxy helps there. These two checks cannot establish an exponent for a rapidly oscillating coefficient. At $n=163840$ the proxy would move the inner second phase by $-1.25\times10^{-6}$ and $-0.63\times10^{-6}$ rad. The corresponding sampled discrepancies are about $-0.019$ rad. This comparison is diagnostic only. No direct deterministic integration or rigorous finite-error enclosure at that order is implied.

## Numerical checks and limitations

- [Coefficient quadrature](coefficients.py) uses 192 Gauss nodes per constant-transmission interval. Changing from 128 nodes changes each complex moment coefficient by less than $8.0\times10^{-14}$. The first two rows are checked against Stage 50.
- [Cycle integration](smooth.py) uses the Stage 46 visibility root solved at 60 decimal digits, then binary64 calculations of the spherical clock, polar integrals and radial residuals. The half-period gap difference is integrated via $H'=(\ell-2)\varphi'$ with a complex-step derivative of a smooth polar quadrature. This avoids subtracting two nearly equal large phases. A Newton solve locates the finite blocking jump. The $u$ intervals are $[0,1],[1,2],[2,4],[4,6],[6,8]$. Refining the $u$, $\mathcal Y$ and log-radial rules from $(10,24,32)$ to $(16,44,56)$ changes $c_m$ by less than $10^{-12}$. At the first five orders the Stage 50 cycle calculation using direct geodesic inversion differs by less than $4.5\times10^{-9}$. Across all eight orders and annuli the largest observed $\lvert\overline Q_m-q_{0m}-hq_{1m}-h^2q_{2m}\rvert/h^3$ is 8.139 or less. This is a grid diagnostic.
- [Masked integration](results/window.json) changes the $u$ and longitude Gauss rules from $(4,5)$ to $(6,7)$, the mesh for interpolating crossing locations from 4096 to 8192 subintervals and the upper cutoff from $u=4.5$ to $5$. The fine calculation uses 51372 and 241115 label panels summed over signs at 640 and 2560. Reevaluating the endpoint phase at the interpolated crossings gives residuals below $1.7\times10^{-9}$ rad across both rules. The largest changes in $c_m$ are $4.89\times10^{-9}$ and $3.26\times10^{-10}$ respectively. These tests do not enclose the approximation or the cutoff error.
- [Primitive and ray checks](results/diagnostics.json) compare the extremal residuals with finite-spin subtracted kernels on a $127\times127$ grid over $[0,5]\times[y_0,y_1]$ at each direct order. The largest changes in summed azimuth, centered half-gap and radial potential ratio are below $2.2\times10^{-7}$, $1.6\times10^{-10}$ and $1.3\times10^{-11}$ respectively. A separate 4096-point Sobol test with seed 535300 compares both signs to the [48-node geodesic inversion](../stage44/disk.py) at each order. It finds no changes of mask or crossing count among 16384 sign-resolved rays. The largest differences in phase and relative unmasked weight are below $1.9\times10^{-6}$ rad and $7.0\times10^{-10}$.
- The [leading window coefficient](results/fresnel.json) is computed with 8192 Fourier modes in each direction and 72 radial Gauss nodes. Halving the Fourier cutoff and using 48 radial nodes changes the coefficient before multiplication by $h^{7/2}$ by less than $3.0\times10^{-10}$. The [finite-radius proxy](results/fold_proxy.json) uses a periodic FFT table, linear interpolation and Gaussian integration split at the window edges. Increasing the table length from $2^{15}$ to $2^{18}$ and the panel order from 24 to 48 changes the predicted corrections by less than $2.0\times10^{-14}$. The proxy uses the same closed radial primitives as the mask calculation. These refinements measure quadrature stability only. Absolute phase accuracy at high $n$ can also be limited by binary64 evaluation of the large endpoint longitude.

## Replay

Run from the project root with the [pinned Python environment](../../reproducibility/requirements.txt) and assertions enabled. [The audit](check.py) recomputes the analytic coefficients, the exponent decomposition, the first and last cycle averages, and the direct-order primitive and ray comparisons. It reads the archived mask quadratures. The sensitivity study has a separate check.

~~~sh
python3.12 -B research/stage53/check.py
python3.12 -B research/stage53/holdout_slope.py --check
~~~

For a full replay in a fresh directory, keep the Stage 50 archives in place. The [comparison](comparison.py) reads the original samples and preserves the separate ensemble. The masked integration is the slowest step. The first command in this block limits numerical libraries to one thread per process.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage53/coefficients.py --output tmp/disk53/coefficients.json
python3.12 -B research/stage53/smooth.py --output tmp/disk53/smooth.json
python3.12 -B research/stage53/comparison.py --directory tmp/disk53
python3.12 -B research/stage53/window.py --workers 2 --output tmp/disk53/window.json
python3.12 -B research/stage53/fresnel.py --output tmp/disk53/fresnel.json
python3.12 -B research/stage53/fold_proxy.py --output tmp/disk53/fold_proxy.json
python3.12 -B research/stage53/check.py --directory tmp/disk53 --save
python3.12 -B research/stage53/figure.py --directory tmp/disk53 --output tmp/disk53/second.png
~~~
