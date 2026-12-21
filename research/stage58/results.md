# Finite error bounds and an independent measurement of disk phase exponents

## What can be resolved at finite order

At three finite spins, the quadratic term in the normalized harmonic magnitude is larger than a certified bound on *all* remaining terms. This holds for both modes and both transmissions studied below. The phase of the second harmonic has a finite-range exponent strictly below $1/3$ at either transmission. A separate experiment at five different orders resolves the same direction of the shift. The finite-range exponents describe how the approach to the limit appears across specified orders. They are compatible with an asymptotic $n^{-1/3}$ correction.

Use the exact polar-order event, inner annulus $[1.24,10]$, observer radius $30$, reference sphere radius $10$, unit radial weight and the longitude mask of half-width $0.30$ centered at $0.70$ rad. Use both signs, $s=2$, $\tau_{\rm edge}=0.45$, spin $\kappa=(2/n)^3$ and the corresponding moving inclination. The calculation concerns the geometric image response of an exterior return in the manuscript band. It prescribes transmission per intervening disk crossing. No fluid or spectral emissivity model enters.

![Second harmonic exponent bounds and independent phase estimates](figures/phase.png)

The bars on the left are rigorous intervals for the physical exponent. Those on the right quantify sampling uncertainty on a different five-order sequence. Removing the theoretical quadratic phase shift moves both estimates closer to $1/3$ and leaves a smaller, measurable shift in the opposite direction.

## Quadratic remainder bounds

Use the [Stage 53 coefficients](../stage53/second_correction.md) with $h=\sqrt{x_e}$ from the finite visibility equation. Write $Q_m$ for the disk moment in units of the physical reference area, $c_m=Q_m/Q_0$ and $\phi_m=\arg(c_m/c_{m,*})$. A superscript $[2]$ denotes the Taylor polynomial through $h^2$ of the indicated quantity. In particular,

$$
\begin{aligned}
Q_m^{[2]}&=q_{0m}+h q_{1m}+h^2 q_{2m},\\
c_m^{[2]}&=c_{m,*}\left[1+hL_m+h^2(K_m+L_m^2/2)\right],\\
M_m^{[2]}&=|c_{m,*}|\left[1+h\Re L_m+h^2(\Re K_m+(\Re L_m)^2/2)\right],\\
\phi_m^{[2]}&=h\Im L_m+h^2\Im K_m.
\end{aligned}
$$

**Finite theorem.** At each $n\in\{2560,10240,40960\}$ the absolute errors of these formulas are strictly below the respective entries in the table **divided by $n$**. The table includes the normalization, physical width, sky outside the core, moving transmission threshold, discontinuous longitude mask and validated integration errors.

| $\mathcal T$ | $m$ | $Q_m$ | $c_m$ | $\lvert c_m\rvert$ | $\phi_m$ (rad) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 0 | 0.805 | — | — | — |
| 1 | 1 | 1.802 | 16.820 | 1.599 | 1.757 |
| 1 | 2 | 7.164 | 61.947 | 1.272 | 5.898 |
| 1/2 | 0 | 0.373 | — | — | — |
| 1/2 | 1 | 0.738 | 16.492 | 2.158 | 2.769 |
| 1/2 | 2 | 3.276 | 59.686 | 1.302 | 9.850 |

For example at $n=2560$ and $\mathcal T=1/2$ the second magnitude has error below $0.000509$ and the phase error is below $0.003848$ rad. Its quadratic magnitude contribution is about $0.00455$, including about $0.00376$ from motion of the blocking boundary. The [audit](check.py) also verifies that all 12 physical magnitudes exceed their corresponding linear approximations. The same strict direction holds for the phase except that the test is inconclusive for $m=1$ at half transmission at the first two orders. The aggregate constants in the table are maxima over **three discrete scenes**. No interpolation in order, spin or inclination is implied.

The [physical reduction](physical.md) extends the Stage 49 necessary-width and tail tests to the annulus. It uses the returning sphere at 10 to cover either possible emitting leg, with a separate charge for the change of source-window decisions. The [validated integration proof](enclosure.md) computes the exact cycle means of the finite spherical model by interval Gauss quadrature. A Fourier estimate then bounds the error from the actual window by radial integration by parts followed by a short Fresnel integral and a monotone phase estimate at the fold. The raw window charges below are in units of the positive edge scale $G_{\rm fe}$, before normalization.

| $n$ | $\kappa$ | Lower bound on initial phase curvature magnitude | Upper bound on window error over both transmissions and all three modes |
| ---: | ---: | ---: | ---: |
| 2560 | $4.76837158203125\times10^{-10}$ | 11220 | $3.767\times10^{-5}$ |
| 10240 | $7.450580596923828125\times10^{-12}$ | 45278 | $6.298\times10^{-6}$ |
| 40960 | $1.16415321826934814453125\times10^{-13}$ | 181668 | $1.183\times10^{-6}$ |

The [full ledger](results/bounds.json) contains order-specific bounds. [Mean integrals](results/mean.json) and [window terms](results/oscillation.json) are stored separately. These are computer-assisted bounds relying on the geometric lemmas cited in the physical reduction and the correctness of the Arb arithmetic implementation.

## Exponents from the physical intervals

Let $\alpha$ be the negative unweighted least-squares slope of $\log|\phi_m|$ against $\log n$. For the three equally spaced log orders the middle point has zero slope weight, giving $\alpha=\log|\phi_m(2560)/\phi_m(40960)|/\log 16$. The adjacent exponents use $\log4$ in the denominator. The [calculation](bounds.py) first verifies the signs and strict decrease of the absolute phases. It evaluates each log ratio with outward-rounded phase intervals.

| $\mathcal T$ | $m$ | 2560 to 10240 | 10240 to 40960 | Three-order exponent |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | $[0.32666,0.32959]$ | $[0.32966,0.33045]$ | $[0.32846,0.32972]$ |
| 1 | 2 | $[0.32605,0.32978]$ | $[0.32938,0.33033]$ | $[0.32808,0.32969]$ |
| 1/2 | 1 | $[0.33238,0.33486]$ | $[0.33303,0.33373]$ | $[0.33297,0.33403]$ |
| 1/2 | 2 | $[0.32833,0.33153]$ | $[0.33034,0.33122]$ | $[0.32967,0.33104]$ |

Both second-harmonic comparisons are below $1/3$ at each adjacent pair. For the transparent first harmonic the two adjacent intervals are disjoint and the exponent increases. The half-transmission first harmonic admits $1/3$. The effect of a small phase coefficient at second order can be comparable to the remaining terms.

## Independent five-order experiment

The [fixed design](design.md) uses new orders $1280,5120,20480,81920,327680$ and 16 fresh scrambled Sobol nets. It was chosen before running the experiment and after seeing the earlier Stage 50 results. All five orders enter every slope. No point from the earlier paired or separate ensembles enters this sample. No order was dropped or replaced.

The [sampler](sample.py) conditions on the admitted source longitude. At fixed $u$, sign and transmission interval, draw $\delta$ uniformly on $[-0.30,0.30]$. Among integers $k$ for which $\Psi=2\pi k-0.70+\delta$ lies in the radial phase range, choose one uniformly. If there are $J$ choices, invert the monotone radial phase and weight by $0.60 J/\Psi_y$. This is the change of variable in the whole window integral, including partial cycles at the ends. Average the pair $\delta,-\delta$ using the same uniform variate for the integer. The third coordinate of each point is the uniform label $u$ on $[0,6]$. This method keeps the finite source phase and evaluates the actual window without rejection or a cycle-mean replacement.

The design has 5,242,880 order-specific three-dimensional inputs, counting their reuse across orders, and 41,943,040 contributions after both signs, both transmission intervals and the longitude pair. Transmissions share the same contributions. Pool the numerator and area across the 16 scrambles before taking their ratio. The [analysis](evaluate.py) deletes each full scramble across all five orders, preserving the correlations. Half-widths below are marginal $t_{15,0.975}$ multiples of jackknife standard errors.

| $\mathcal T$ | $m$ | Power 15 prefix | Power 16 primary | Quadratic prediction | After subtracting $h^2\Im K_m$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.329737 | $0.329729\pm0.000037$ | 0.329703 | $0.333428\pm0.000036$ |
| 1 | 2 | 0.329500 | $0.329524\pm0.000105$ | 0.329353 | $0.333569\pm0.000103$ |
| 1/2 | 1 | 0.333518 | $0.333513\pm0.000019$ | 0.333144 | $0.333771\pm0.000019$ |
| 1/2 | 2 | 0.330826 | $0.330838\pm0.000052$ | 0.330036 | $0.334187\pm0.000051$ |

For these orders the exact linear variable $h$ has finite-range exponent 0.333402. The first column and the primary sample use nested points. The correction moves both second-harmonic exponents closer to $1/3$, but the remaining shifts exceed their nominal sampling half-widths. The half-transmission second mode illustrates why the regression should retain finite-range effects. A free $a h+b h^2$ fit to the phase returns $a=-12.6009\pm0.0034$ and $b=2.128\pm0.072$, whereas the asymptotic coefficients are approximately $-12.6336$ and $3.170$. High precision in a finite-range fit does not remove bias from omitted terms.

As a separate numerical diagnostic the [finite cycle means and radial fold proxy](diagnostics.py) yield exponents 0.329706, 0.329550, 0.333501 and 0.330849 in table order. The new slopes are within 1.45 estimated standard errors of these values. This comparison uses only the auxiliary finite formulas of Stage 53. It has no interval error guarantee. The slope data support the direction and size of the finite drift in the second phase. The asymptotic exponent itself follows from the [analytic expansion](../stage53/second_correction.md).

The numerical sample retains the spherical log-width representation with finite polar, blocking and sky functions. For the two radial residuals it uses the extremal primitives of the Stage 50 supplementary calculation. A test against the 48-node geodesic inversion on 2048 additional points per sign and order gave no window or blocker flips, maximum phase difference below $3.4\times10^{-6}$ rad and relative weight difference below $7.2\times10^{-12}$. The maximum radial phase inversion residual within the sampling model was below $1.2\times10^{-10}$ rad. The randomizations and order grid are independent of the preceding study. The geodesic formulas, source assumptions and analytic phase limit are shared. Sampling errors exclude numerical systematics and simultaneous testing. The rigorous three-scene bounds do not apply at these five different orders.

[Raw scramble moments](results/sample.json) · [Slopes, phases and two-coefficient fits](results/exponents.json) · [Auxiliary comparison](results/diagnostics.json)

## Replay

Use the [pinned environment](../../reproducibility/requirements.txt) with assertions enabled. From the project root the fast audit recomputes the coefficients and final finite bounds from the archived mean and oscillatory ledgers, checks the rounded tables and refits the new sample.

~~~sh
python3.12 -B research/stage58/check.py
~~~

For the geometric inputs first follow the [Stage 49 replay](../stage49/tube/reduction.md#replay), including the [direct quartic width check](../stage49/tube/reduction.md#independent-check-of-the-two-geometric-inputs). The following block rebuilds the complete Stage 58 evidence in a fresh directory. The last audit compares the smooth integrals with Stage 53 as an independent implementation check. No earlier phase sample enters the fit.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage58/mean.py --output tmp/disk58/mean.json
python3.12 -B research/stage58/oscillation.py --output tmp/disk58/oscillation.json
python3.12 -B research/stage58/bounds.py --directory tmp/disk58
python3.12 -B research/stage58/sample.py --workers 1 --output tmp/disk58/sample.json
python3.12 -B research/stage58/evaluate.py --directory tmp/disk58
python3.12 -B research/stage58/diagnostics.py --directory tmp/disk58
python3.12 -B research/stage58/figure.py --directory tmp/disk58 --output tmp/disk58/phase.png
python3.12 -B research/stage58/check.py --directory tmp/disk58
~~~
