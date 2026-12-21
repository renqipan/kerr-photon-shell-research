# How much does the final order affect the fitted exponent?

The [five-order disk study](../stage50/convergence.md) identified a discrepancy between the original paired sample and the smooth calculation at $n=163840$. A [separate sample](../stage50/holdout.py) with 16 fresh scrambles and a different radial calculation was run after inspecting that discrepancy. Here we change only that final point. The other four orders, limiting phase, sign convention and regression weights stay fixed. We report both fits because this choice was made after inspection.

| Transmission | $m$ | Original paired fit | Separate final point | Change | Quadratic theory |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | $0.32633\pm0.00658$ | $0.32917\pm0.00526$ | $0.00284\pm0.00776$ | 0.32876 |
| 1 | 2 | $0.31576\pm0.00733$ | $0.32586\pm0.00944$ | $0.01010\pm0.01118$ | 0.32832 |
| $1/2$ | 1 | $0.33016\pm0.00466$ | $0.33396\pm0.00462$ | $0.00380\pm0.00630$ | 0.33312 |
| $1/2$ | 2 | $0.31868\pm0.00756$ | $0.32932\pm0.00798$ | $0.01064\pm0.01023$ | 0.32919 |

Entries after the $\pm$ sign are approximate marginal 95% sampling half-widths. Both second-harmonic exponents using the separate final point are consistent with the [quadratic prediction](second_correction.md) and with $1/3$ at this precision. The predicted downward drift is considerably smaller than the shift caused by changing just one sample. These data cannot isolate the quadratic term by a free power-law fit. The comparison of the [analytic coefficients with smooth quadrature](results.md) is a more direct test of that term.

## Calculation

With $x_j=\log n_j$, put $w_j=-(x_j-\bar x)/\sum_i(x_i-\bar x)^2$ and let $\phi_j$ be the argument of the pooled harmonic relative to its limiting coefficient. The fitted exponent is $\sum_j w_j\log|\phi_j|$. In particular the sensitivity to the last point is exactly

$$
p_{\rm alt}-p_{\rm paired}=w_5\log\left|\frac{\phi_{5,\rm alt}}{\phi_{5,\rm paired}}\right|,
\qquad w_5=-\frac{1}{5\log 4}.
$$

All deletions stay on the same phase branch. For the alternative exponent, the first four terms form one statistic of the 12 original paired scrambles. The final term depends only on the 16 independent new scrambles. For the change of exponent, the original contribution is just the negative of the fifth paired term. Taking a difference of two independent five-point error budgets would lose the exact cancellation of the first four terms.

For each group $g$ of size $N_g$ remove an entire scramble, recompute the ratio of mean complex numerator to mean area and evaluate that group's contribution $a_{g,-i}$. The two jackknife variances add, with an approximate Welch–Satterthwaite degrees of freedom for the multiplier,

$$
V_g=\frac{N_g-1}{N_g}\sum_i(a_{g,-i}-\bar a_{g,-})^2,\quad
V=V_1+V_2,\quad
\nu=\frac{V^2}{V_1^2/(N_1-1)+V_2^2/(N_2-1)}.
$$

The reported half-width is $t_{\nu,0.975}\sqrt V$. This procedure accounts for pairing within each ensemble. It does not adjust for post-selection, simultaneous testing, shared geodesic assumptions, or the change of radial solver in the last sample. The small excess of the half-transmission $m=2$ change over its nominal half-width therefore warrants a replication with a fixed design before drawing an inference about bias.

Run the [calculation](holdout_slope.py) from the project root to recompute the [saved results](results/holdout_slope.json) from the two raw moment archives.

~~~sh
python3.12 -B research/stage53/holdout_slope.py --check
~~~
