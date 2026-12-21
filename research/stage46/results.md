# Finite-order arrival times on the moving subcritical edge

The leading Gamma law of the [manuscript](../../manuscript/main.tex) resolves the typical time spread. It misses a measurable fraction of late rays because one integer polar order spans a full phase interval. The interval shifts a one-sided density proportional to $z^{-1/2}$ by a distance of order $n^{-1/3}$. Integrating through the displaced edge produces a probability of order $n^{-1/6}$. Counting both polar signs with their actual widths matters.

This result concerns the geometric, unmasked sphere-to-observer return at $R_s=10M$, $R_o=30M$. It assumes $s$ and $\tau_{\rm edge}$ stay in compact subsets of $(0,\infty)$. It is a joint near-extremal limit with changing spin and inclination. The law is conditional on order $n$, with no emission or radiative-transfer model.

## What the exponent describes

Use $D_t=x_e^{3/2}(n\tau_e-\mathsf t)$, $Y=(D_t-I_e)/B_t$, $h=\sqrt{x_e}$ and $A=x_e^{3/2}\tau_e/B_t\sim T_* h$. Late arrival corresponds to small deficit. The [derivation](finite_bin_theory.md) gives the moving profile and the first two terms at the finite spherical intercept,

$$
P_e=\Pr(D_t\le I_e)=\frac{2}{3}\sqrt{\frac{T_*}{\pi}}
\left(\frac{s\tau_{\rm edge}}n\right)^{1/6}
\left[1-\frac75 T_*\left(\frac{s\tau_{\rm edge}}n\right)^{1/3}
+O(n^{-2/3})\right].
$$

At the limiting intercept $8$ the leading term is multiplied by $(1+B_R)^{3/2}$, where $B_R=0.9340943830\ldots$ for these endpoints. The two intercepts differ at the scale of the bin. For the two corresponding normalizations the same leading probabilities also give the Kolmogorov distances to the limiting law. This last statement needs a uniform upper bound in addition to the two threshold calculations. At a fixed strictly positive $Y$ the leading discrepancy can instead be $O(n^{-2/3})$. In fact the mean phase is $O(h)$, so away from the onset the linear and quadratic terms of a Taylor expansion of the bin convolution are both $O(h^2)$ corrections.

The [extended calculation](launch_correction.md) includes the observer launch displacement and radial variation across the phase bin. The signed expansion and a normalized positive probability model each have uniform CDF error $O(h^4)=O(n^{-4/3})$ on these paths. These estimates give orders of remainders. They do not provide explicit finite-spin constants.

![Onset probabilities, launch correction and sampled CDF error](figures/finite_order.png)

In the figure the markers in (a) come from numerical boundary integration. Panel (b) divides the residual after the quadratic onset terms by the predicted launch correction. Panel (c) compares 15 thresholds per order, including three fixed positive thresholds and both intercepts. The smallest plotted errors approach numerical sensitivity. The denser scan below has a different set of thresholds.

## Independent tests and the range of useful accuracy

The [five-path validation](validation/validation.md) uses 36 cases, with up to $n=2\,684\,354\,560$. Its finite-spin phase-boundary integrator was implemented independently of the earlier sampled CDF and of this expansion. Across paths the final effective exponents for $P_e$ lie in $[0.16567,0.16628]$. The leading-normalized residual divided by $A$ lies in $[-1.39945,-1.39879]$ at the largest order. The prediction is $-7/5$. Additional numerical quartic inversion at three orders shares the angular geometry and label panels with the reference. Across seven thresholds per order the maximum sign-resolved difference is below $6.35\times10^{-13}$. Twelve individual nonzero-width rays were also checked at high precision.

The [onset checks](results/onset.json) use the exact $A$ to isolate smaller terms. For $s=2$, $\tau_{\rm edge}=0.45$ the launch residual ratio in panel (b) rises from $0.714$ at $n=2560$ to $0.846$ at $40960$ and $0.985$ at the largest order. The measured cubic endpoint coefficient $[8-4T_*B_R h+4h^2-I_e]/h^3$ reaches $53.6396$, compared with $53.6466$ analytically. Subtractions at this order have lower relative accuracy than the probabilities themselves.

The [dense scan](results/cdf.json) covers $(s,\tau_{\rm edge})=(1,0.2),(2,0.45),(4,0.8)$ at four common orders and one extra reference case at $640$. Each uses the union of 551 thresholds from $-0.5$ to $5$ in $Y$, 63 moving thresholds from $-1.1$ to $2$ in $Y/A$, and the two intercepts. Counting shared thresholds once gives 614 per case. The table reports maximum absolute CDF discrepancies for the **reference path** $(2,0.45)$.

| $n$ | Gamma limit | Tilted bin | Radial | Radial and angular | Full signed | Positive law |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 640 | 0.11448 | 0.002298 | 0.0001759 | 0.0001804 | $4.92\times10^{-5}$ | $7.98\times10^{-5}$ |
| 2560 | 0.09761 | 0.000894 | $4.47\times10^{-5}$ | $4.61\times10^{-5}$ | $7.71\times10^{-6}$ | $1.24\times10^{-5}$ |
| 10240 | 0.08102 | 0.000352 | $1.12\times10^{-5}$ | $1.16\times10^{-5}$ | $1.22\times10^{-6}$ | $1.96\times10^{-6}$ |
| 40960 | 0.06614 | 0.000139 | $2.76\times10^{-6}$ | $2.89\times10^{-6}$ | $1.92\times10^{-7}$ | $3.09\times10^{-7}$ |
| 655360 | 0.04288 | $2.19\times10^{-5}$ | $1.64\times10^{-7}$ | $1.77\times10^{-7}$ | $4.80\times10^{-9}$ | $7.68\times10^{-9}$ |

The angular endpoint term alone slightly increases the maximum error on this path. The launch contribution has the opposite sign near the onset. The full signed formula improves the maximum at all 13 settings. The [positive law](results/positive.json) preserves normalization and monotonicity and can have a larger error at the same order. Between the last two dense orders, the three signed-error exponents lie between $1.3313$ and $1.3336$. The coefficient of $h^4$ varies strongly across paths. For $(4,0.8)$ the sampled maximum for the signed law occurs at the last fixed threshold $Y=5$. No numerical maximum here is a bound over all real thresholds.

On these grids both Gamma discrepancies attain their sampled maxima at the respective intercepts. Varying the reference label rule and cutoff changes the combined CDF by less than $2.0\times10^{-13}$. Doubling the phase rule from 64 to 128 nodes changes the signed approximations by less than $2.5\times10^{-15}$ and the positive model by less than $1.9\times10^{-12}$. These are refinement checks. In particular they omit any error shared by both resolutions. The independent radial and phase comparisons, their numerical limitations, and the role of the logarithmic approximation at the highest orders are detailed in the validation record.

## Using the positive arrival-time CDF

The callable in [probability.py](probability.py) takes a time offset in units of $M$ relative to $n\tau_e$. Given an archived edge row it needs no ray solver. From the stage directory the following evaluates the probability of arrival by the time corresponding to $D_t=I_e$.

~~~python
import json
from pathlib import Path
from probability import time_cdf

cases = json.loads(Path("results/cdf.json").read_text())["rows"]
edge = next(r for r in cases if r["s"] == 2 and r["n"] == 40960)
offset = -edge["I_e"] / edge["x_e"]**1.5
print(time_cdf([offset], edge)[0])
~~~

## Replay

Use the [pinned dependencies](../../reproducibility/requirements.txt). From the repository root the fast check uses saved probabilities and reevaluates the approximations. It verifies the 7982 dense thresholds, the two signs and the agreement of the archived comparisons.

~~~sh
python3.12 -B research/stage46/check.py
~~~

For a fresh calculation, first regenerate the three independent datasets using the [validation commands](validation/validation.md#replay). Then run

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage46/scan_cdf.py --workers 3
python3.12 -B research/stage46/refined_cdf.py
python3.12 -B research/stage46/onset.py
python3.12 -B research/stage46/probability.py
python3.12 -B research/stage46/check.py
python3.12 -B research/stage46/figure.py
~~~

The [dense driver](scan_cdf.py) uses [the first three expansions](corrected_cdf.py) and [the launch correction](refined_cdf.py). The latter script separately produces the [15-threshold comparison](results/refined.json) for all 36 cases. The [onset test](onset.py) computes the polar primitive moment and the two endpoint series. All curve coefficients are fixed before reading the numerical probabilities.
