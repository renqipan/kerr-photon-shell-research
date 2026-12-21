# Finite-order convergence of the annulus harmonics

## What changes at finite order

The [first correction](first_correction.md) predicts a leading displacement proportional to $h=\sqrt{x_e}\sim(s\tau_{\rm edge}/n)^{1/3}$ for an extended disk. The radial measure tilts toward larger radii. This changes the magnitude through a complex covariance. The phase also responds to unequal weights of the two polar signs and to the two finite radial legs. These predictions assume a fixed annulus, a moving subcritical inclination and a positive limiting transmitted area. The observable is the geometric response of one polar order. The calculation contains no fluid, redshift or spectral emission model.

For the inner annulus $1.24\le R/M\le10$, $s=2$, $\tau_{\rm edge}=0.45$ and the manuscript window of half-width $0.30$ centered at $0.70$ rad, let $c_m$ be the complex harmonic normalized by the selected disk area. Write $\Delta\varphi_m=\arg(c_m/c_{m,*})$ in radians. Direct integration of the limiting radial kernel gives

| Transmission | $m$ | $\lvert c_{m,*}\rvert$ | Coefficient of $h$ in $\lvert c_m\rvert$ | Coefficient of $h$ in $\Delta\varphi_m$ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 1 | 0.544087 | $-0.253929$ | $-5.729234$ |
| 1 | 2 | 0.201546 | $-0.154221$ | $-12.719120$ |
| $1/2$ | 1 | 0.632310 | $-0.174118$ | $-5.811412$ |
| $1/2$ | 2 | 0.229999 | $-0.127392$ | $-12.633616$ |

The coefficients come from [one-dimensional quadrature](average.py) before any sampled harmonics are read. The factor $h$ falls by approximately $4^{-1/3}$ when the order quadruples. The order sequence changes both the spin and the inclination.

## Direct ray comparison

![Five orders of the annulus response](figures/paired.png)

Open circles give paired numerical samples with marginal 95% jackknife half-widths. Diamonds near the highest order show the separate high-resolution check, moved slightly left for visibility. Squares at $h=0$ give the analytic limits. Solid lines join the smooth finite-order cycle averages. Dashed lines show the predicted first correction. Some phase error bars are smaller than their symbols.

| $n$ | Transparent $\lvert c_1\rvert$ | Half $\lvert c_1\rvert$ | Transparent $\lvert c_2\rvert$ | Half $\lvert c_2\rvert$ |
| ---: | ---: | ---: | ---: | ---: |
| 640 | $0.51860\pm0.00236$ | $0.61881\pm0.00168$ | $0.18657\pm0.00296$ | $0.22772\pm0.00256$ |
| 2560 | $0.52595\pm0.00274$ | $0.62175\pm0.00183$ | $0.19038\pm0.00312$ | $0.22529\pm0.00262$ |
| 10240 | $0.53350\pm0.00195$ | $0.62605\pm0.00167$ | $0.19536\pm0.00442$ | $0.22683\pm0.00384$ |
| 40960 | $0.53710\pm0.00241$ | $0.62751\pm0.00194$ | $0.19580\pm0.00322$ | $0.22545\pm0.00331$ |
| 163840 | $0.53697\pm0.00211$ | $0.62716\pm0.00164$ | $0.19637\pm0.00205$ | $0.22504\pm0.00216$ |

The paired first-harmonic gain from attenuation remains positive at each order. The normalized half-to-full ratio falls from $1.1932\pm0.0024$ at 640 to $1.16795\pm0.00182$ at 163840. Its limiting value is $1.16215$. The absolute first-harmonic ratio stays between 0.524 and 0.527 in the five pooled estimates. The normalization by the much smaller transmitted area is essential to interpreting the gain.

The first-harmonic phase offset for the transparent disk changes from $-0.62136\pm0.00491$ to $-0.10309\pm0.00467$ rad. At half transmission it changes from $-0.65093\pm0.00358$ to $-0.10559\pm0.00363$ rad. In both modes and transmissions the phase approaches its limit monotonically in the paired estimates. The magnitudes are harder to resolve. For example, the final transparent first-harmonic increment is $-0.00013\pm0.00323$. It does not distinguish a small increase from a decrease.

| Transmission | $m$ | Phase exponent, five orders | Phase exponent, last three | Fitted $h$ coefficient in magnitude | Fitted $h$ coefficient in phase |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | $0.3263\pm0.0066$ | $0.3225\pm0.0180$ | $-0.288\pm0.054$ | $-5.701\pm0.160$ |
| 1 | 2 | $0.3158\pm0.0073$ | $0.2955\pm0.0238$ | $-0.201\pm0.070$ | $-12.777\pm0.358$ |
| $1/2$ | 1 | $0.3302\pm0.0047$ | $0.3235\pm0.0136$ | $-0.195\pm0.044$ | $-5.792\pm0.124$ |
| $1/2$ | 2 | $0.3187\pm0.0076$ | $0.2983\pm0.0219$ | $-0.167\pm0.071$ | $-12.625\pm0.329$ |

The directly fitted phase exponents are finite-range quantities. In particular both $m=2$ fits over five orders and over the final three fall below $1/3$ by more than their nominal half-widths. The data alone do not establish a clean power law there. In fits that allow a second-order displacement, the analytic linear coefficients lie inside the marginal sampling half-widths for all four magnitude and all four phase estimates. These two observations test different claims.

### Independent comparison at order 40960

The [Stage 47 samples](../stage47/disk_sampling.md) were excluded from all fits. Their higher-resolution transparent and half-transmission first-harmonic magnitudes are $0.536748\pm0.000960$ and $0.627458\pm0.000722$, compared with $0.536975$ and $0.627433$ from the analytic first correction. For the broad and narrow controls, their first magnitudes are $0.362337\pm0.002016$ and $0.831556\pm0.000543$. The corresponding predictions are $0.363516$ and $0.831986$. For the narrow disk the predicted first correction to the magnitude is below $10^{-7}$, too small to resolve with these samples. All eight magnitude predictions lie within the Stage 47 sampling half-widths. The inner transparent first phase differs from the first correction by about $0.00295$ rad, larger than its $0.00220$ sampling half-width. [Control data](results/controls.json)

## Sampling and error analysis

The [sampling driver](paired.py) uses 12 independent base seeds generated by splitting a NumPy seed sequence rooted at 50092311. All stratum seeds are disjoint from the [Stage 47](../stage47/disk_sampling.md) and Stage 44 runs. Within one replicate all five orders, both signs, both transmissions and nested central powers $14,16,17,18$ share the same Sobol scramble for each of three strata in $\sqrt{z_e}$. The masks and crossing counts are recomputed at each order. The sampled radial variable is $y=\mathcal Y(R)$. The central stratum uses $2^p$ points per sign and the end strata use $2^{p-6}$ and $2^{p-5}$. Each finest order and replicate contains 548,864 sign-resolved rays, giving 32,931,840 across the design. Nested lower resolutions reuse these rays. The two transmissions reuse each trace.

For each order and transmission, the pooled complex coefficient is the ratio of the mean of the complex numerator to the mean of the real area. The [analysis](analyze.py) deletes one complete base seed at a time, preserving every dependence across orders and transmissions. A reported sampling half-width is $t_{11,0.975}$ times the standard jackknife error of the indicated statistic. These are marginal, approximate sampling diagnostics. No coverage claim is made for simultaneous inference, discretization errors or shared ray-solver bias. Matching the points accounts for correlations even when an oscillatory mask makes the variance reduction small.

For phase, define the effective convergence exponent as the negative unweighted least-squares slope of $\log|\Delta\varphi_m|$ against $\log n$. We report the fit over all five orders and over the final three. The phase remains on a single continuous branch and has the same sign in every deletion. For both magnitude and phase the separate two-term diagnostic fits $a h+b h^2$ to the deviation from the independently calculated limit. An $O(h^2)$ analytical remainder need not have a constant coefficient. Consequently this regression checks consistency of $a$ over a finite range. It cannot supply a proof of the rate.

### Smooth comparison

The [cycle average](results/average.json) replaces $f(-\Psi)e^{im\Psi}$ by its mean $F_m$ before integration, leaving the finite polar signs, clock inversion, weights, gap and disk counts intact. Its difference from the physical windowed calculation is $O(x_e)$ by the radial averaging argument. At a given finite order that term can be visible. This computation shares geodesic routines with the randomized sample, but removes the rapidly oscillating window exactly in the auxiliary integral.

At fixed $\sqrt{z_e}$ the outgoing blocking boundary is found by equating the lapse from the inner rim to $T$ with the spherical impacts. The exponentially small width is omitted only in locating the split, and both integer counts are rechecked using the solved width at each quadrature point. The radial domain is also split at $y_s+0.05$. Four Gaussian panels in $\sqrt{z_e}$ cover $[0,6]$. Coarse and fine rules have $(8,20,32)$ and $(16,40,48)$ nodes per label panel, radial interval and geodesic integration panel, respectively. The sphere denominator is common to both rules at each order.

In the smooth integral the transparent first-harmonic magnitude divided difference $[\lvert c_1\rvert-\lvert c_{1,*}\rvert]/h$ moves from $-0.23435$ at 640 to $-0.25031$ at 163840, approaching the prediction $-0.25393$. At half transmission it goes from $-0.12565$ to $-0.16440$, approaching $-0.17412$. The smooth second magnitude at half transmission goes from 0.22726 at 640 to 0.22564 at 2560 before turning up to 0.22804 at 163840. This illustrates how two terms can compete over the finite range. Refining the smooth integral changes any pooled complex coefficient by less than $6.7\times10^{-11}$.

### Radial error at the highest order

The 28-node radial calculation has maximum terminal residual below $1.17\times10^{-10}$ half-periods. Numerical estimates of the omitted positive mass beyond $z=36$ are below $4.32\times10^{-15}G$ at all five orders. At common power 14 in each order, changing from 28 to 48 nodes changes pooled complex coefficients by at most $1.66\times10^{-7}$. By comparison, changing the sampling power from 17 to 18 at fixed radial resolution changes a pooled magnitude by up to 0.00188.

The [individual mask test](sensitivity.py) at $n=163840$ uses all 548,864 rays from the first power-18 scramble and 34,304 rays from each other scramble at power 14. Relative to 48 nodes, the historical 20-node rule changes 359 of 926,208 source-window decisions. The 28-node rule changes none of those decisions. No blocking count changes. The largest sampled phase change falls from about $1.30\times10^{-3}$ to below $1.7\times10^{-6}$ rad. At full power on the first seed the largest complex coefficient change falls from 0.00105 to $1.69\times10^{-7}$. These tests support raising the radial rule at large orders. They supply no deterministic guarantee on untested rays. [Radial data](results/sensitivity.json)

### A separate check of the highest order

At $n=163840$ the paired transparent first magnitude lies 2.81 estimated standard errors below the cycle average. The half-transmission value lies 3.03 below. For the second harmonic the paired phase offsets differ from the smooth calculation by 3.38 and 3.29 standard errors. A smooth cycle mean can itself differ from the windowed integral at order $x_e$. To investigate the discrepancies we ran a separate [high-resolution check](holdout.py) after inspecting the paired results. These data were excluded from all order fits and the paired uncertainties above.

The check uses 16 new independent scrambles with root 50092312 and power 19, totaling 17,563,648 sign-resolved rays at this order. The same source mask is applied ray by ray. The retained spherical-width expression and explicit subtracted radial primitives replace the direct radial inversion. The polar and sky routines remain common. For $t=r-1$, $W=\sqrt{4t+(t+x)^2}$ and $[B]_x^{R-1}=B(R-1)-B(x)$, the extremal spherical residuals on each leg are

$$
\begin{aligned}
J_\phi(x,R)&=\left[\frac{W}{xt}\right]_x^{R-1},\\
J_D(x,R)&=\left[
W+2\log(t+2+x+W)+2\log(2+x+x^2/t+xW/t)
\right]_x^{R-1}.
\end{aligned}
$$

Differentiation gives the spherical integrands after removing the radial kernel at the spherical orbit. We add these residuals to the corresponding constant rates times the crossing-constrained Mino time. At this order $\kappa=1.82\times10^{-15}$ approximately, and $1-a$ is below binary64 resolution. The nonzero $\kappa$ is retained in the log-width factor and the geometric routines. In a comparison to the 48-node full radial solver on 8192 test rays, the maximum phase change was below $1.2\times10^{-6}$ rad and the maximum relative weight change below $4.6\times10^{-12}$. No masks or counts changed. This check is restricted to the highest order.

| Transmission | $m$ | Separate magnitude | Smooth magnitude | Separate phase offset (rad) | Smooth phase offset (rad) |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | $0.53952\pm0.00183$ | 0.53967 | $-0.10108\pm0.00340$ | $-0.10060$ |
| 1 | 2 | $0.19888\pm0.00215$ | 0.19888 | $-0.22629\pm0.01409$ | $-0.22324$ |
| $1/2$ | 1 | $0.62921\pm0.00145$ | 0.62941 | $-0.10285\pm0.00313$ | $-0.10252$ |
| $1/2$ | 2 | $0.22769\pm0.00237$ | 0.22804 | $-0.22372\pm0.01182$ | $-0.22195$ |

The [separate estimates](results/holdout.json), whose marginal jackknife half-widths use a $t_{15}$ multiplier, are consistent with the cycle mean at this resolution. This weakens the evidence for a systematic discrepancy in the paired final point. The two sets of data still share geometric assumptions, and the individual samples do not identify a unique cause for their difference.

## Five orders on the other annuli

The [outer-ring experiment](outer_orders.py) repeats the five-order fits with transparent broad ($3\le R/M\le18$) and narrow ($9.5\le R/M\le10.5$) annuli. Both have zero blocking count. We use 28 radial nodes and eight independent scrambles, paired across orders. In the [first run](results/outer_orders.json) the annuli share those scrambles, with seed root 50092313, central power 14 and 2,744,320 sign-resolved rays in total. After inspecting the broad-annulus fits we ran [a separate refinement](results/broad_orders.json) there with seed root 50092314, central power 16 and 5,488,640 rays. No scramble is shared between runs or with the inner-disk and Stage 47 samples. The fits remain separate. Each half-width uses the delete-one-scramble jackknife with a $t_{7,0.975}$ multiplier.

| Annulus | Power | $m$ | Phase exponent | Fitted $h$ coefficient in magnitude | Fitted $h$ coefficient in phase |
| --- | ---: | ---: | ---: | ---: | ---: |
| Broad | 14 | 1 | $0.3647\pm0.0582$ | $0.088\pm0.445$ | $-5.566\pm0.329$ |
| Broad | 14 | 2 | $0.3401\pm0.1155$ | $-0.247\pm0.200$ | $-12.810\pm4.896$ |
| Broad | 16 | 1 | $0.3446\pm0.0445$ | $-0.153\pm0.113$ | $-5.974\pm0.553$ |
| Broad | 16 | 2 | $0.3402\pm0.0633$ | $-0.024\pm0.147$ | $-11.155\pm2.341$ |
| Narrow | 14 | 1 | $0.3255\pm0.0111$ | $0.0067\pm0.0530$ | $-6.040\pm0.266$ |
| Narrow | 14 | 2 | $0.3231\pm0.0138$ | $0.0089\pm0.1738$ | $-12.769\pm0.746$ |

The broad-annulus phase coefficients predicted by the radial integral are $-6.0993$ and $-13.1677$. Its magnitude coefficients are $-0.05553$ and $-0.02728$. At power 14 the first phase coefficient and the second magnitude coefficient lie outside the nominal sampling intervals. Both discrepancies weaken with fresh samples at power 16. Even at that resolution the second phase coefficient has a large uncertainty. More points per scramble need not reduce the realized jackknife width in two independent small ensembles.

For the narrow annulus both predicted phase coefficients ($-6.2278$ and $-13.2761$) fall inside the reported intervals. Its predicted magnitude coefficients are only $-3.29\times10^{-6}$ and $-6.94\times10^{-6}$. The finite-range phase data are consistent with a leading $n^{-1/3}$ correction, while the magnitude samples cannot distinguish those small slopes from zero. Resolving a universal exponent by fitting magnitudes across all three annuli would require controlling this cancellation.

## Replay

Use the [pinned environment](../../reproducibility/requirements.txt) and run from the project root. The smaller checks use the saved replicate moments and do not trace rays.

~~~sh
python3.12 -B research/stage50/check.py
python3.12 -B research/stage50/outer_orders.py --check
python3.12 -B research/stage50/outer_orders.py --broad --check
~~~

To regenerate the experiment, choose a fresh output directory and keep assertions enabled. For interrupted sampling use the same command with the additional option --resume.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage50/paired.py --workers 3 --output tmp/disk50/paired.json
python3.12 -B research/stage50/average.py --output tmp/disk50/average.json
python3.12 -B research/stage50/controls.py --output tmp/disk50/controls.json
python3.12 -B research/stage50/sensitivity.py --directory tmp/disk50 --workers 2
python3.12 -B research/stage50/holdout.py --directory tmp/disk50 --workers 2
python3.12 -B research/stage50/analyze.py --input tmp/disk50 --output tmp/disk50/estimates.json
python3.12 -B research/stage50/check.py --directory tmp/disk50
python3.12 -B research/stage50/figure.py --input tmp/disk50/estimates.json --output tmp/disk50/paired.png
python3.12 -B research/stage50/outer_orders.py --output tmp/disk50/outer_orders.json
python3.12 -B research/stage50/outer_orders.py --broad --output tmp/disk50/broad_orders.json
~~~

The [raw moments](results/paired.json) are scaled by the common radial exponential, factored out at each order. Each scene records its corresponding sphere denominator in the same scale. The [estimates](results/estimates.json) retain the individual real and imaginary parts, changes under resolution, adjacent-order paired differences, transmission ratios, and all reported finite-range fits.
