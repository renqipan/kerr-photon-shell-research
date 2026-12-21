# Independent randomizations of the equatorial disk harmonics

## Main result

In the inner annulus, reducing transmission to $1/2$ increases the normalized first-harmonic magnitude by $16.90\%$ while reducing the unnormalized geometric first harmonic to $52.63\%$ of its transparent value. The normalized increase survives independent resampling. Here and below the $\pm$ values are marginal jackknife sampling half-widths using a 95% Student multiplier. Systematic errors are examined separately.

| Inner annulus | Transparent | Half transmission | Half / transparent | Limiting ratio |
| --- | ---: | ---: | ---: | ---: |
| $A_{\rm d}/G$ | $0.113344\pm0.000144$ | $0.051029\pm0.000074$ | $0.450217\pm0.000191$ | 0.452298 |
| $\lvert c_1\rvert$ | $0.536748\pm0.000960$ | $0.627458\pm0.000722$ | $1.168998\pm0.000904$ | 1.162149 |
| $\lvert Q_1\rvert$ | $0.060837\pm0.000147$ | $0.032019\pm0.000070$ | $0.526303\pm0.000276$ | 0.525638 |
| $\lvert c_2\rvert$ | $0.196260\pm0.001335$ | $0.226193\pm0.001176$ | $1.152513\pm0.002449$ | 1.141176 |
| $\lvert Q_2\rvert$ | $0.022245\pm0.000154$ | $0.011543\pm0.000065$ | $0.518881\pm0.001041$ | 0.516152 |

The direct paired change in $\lvert c_1\rvert$ is $0.090710\pm0.000348$. Its bootstrap percentile range is $[0.090397,0.091007]$. The paired unnormalized first-harmonic ratio has bootstrap range $[0.526053,0.526544]$. The signal is geometric. No detectability inference follows without the absolute solid angle and the source emission model.

### Resolution and complex coefficients

| Inner annulus | $\operatorname{Re} c_m$ | $\operatorname{Im} c_m$ | Change in magnitude, $p=19\to20$ | Paired SE of change | Limiting magnitude |
| --- | ---: | ---: | ---: | ---: | ---: |
| $m=1$, transparent | $0.406862\pm0.000889$ | $-0.350089\pm0.001237$ | $-0.000284$ | 0.000427 | 0.544087 |
| $m=1$, half | $0.454848\pm0.000782$ | $-0.432222\pm0.000937$ | $-0.000128$ | 0.000291 | 0.632310 |
| $m=2$, transparent | $-0.060741\pm0.001357$ | $-0.186624\pm0.001339$ | $-0.000330$ | 0.000447 | 0.201546 |
| $m=2$, half | $-0.057249\pm0.001319$ | $-0.218828\pm0.001179$ | $-0.000085$ | 0.000404 | 0.229999 |

The pooled transparent first harmonic at $p=18,19,20$ has magnitudes $0.537206,0.537032,0.536748$. The new fine value lies above the old two-seed range $0.528$–$0.534$. It remains below the limiting magnitude by $0.00734$, considerably more than the new sampling half-width. All four inner magnitudes are below their asymptotic limits. A single finite order cannot establish a rate or uniquely identify the source of the offset. The absolute last-step changes in the paired area ratio, normalized first-harmonic ratio and unnormalized first-harmonic ratio are respectively $0.000127$, $0.000379$ and $0.000022$.

### Outer annuli

At $p=19$ the broad annulus has $A_{\rm d}/G=0.024318\pm0.000105$, $\lvert c_1\rvert=0.362337\pm0.002016$ and $\lvert c_2\rvert=0.103770\pm0.002384$. The last step changes the two magnitudes by $+0.000211$ and $+0.000728$. The second harmonic is consistent with the $0.104050$ limit at this sampling precision. The earlier two-seed result near $0.111$ does not establish an excess. The first-harmonic offset of $-0.002734$ is small enough that additional randomizations would be useful.

The narrow annulus gives $A_{\rm d}/G=0.0008099\pm0.0000037$, $\lvert c_1\rvert=0.831556\pm0.000543$ and $\lvert c_2\rvert=0.415725\pm0.001743$. The last step changes the two magnitudes by $-0.000390$ and $-0.001218$. Both limiting magnitudes, $0.831986$ and $0.416511$, are within the sampling half-widths.

### Radial quadrature and mask decisions

The [radial check](check_radial.py) repeats both radial rules on identical $p=14$ points, tracking the angular window decision and the phase separately. With subscripts for the radial node count, form $c_{20}$, a hybrid $c_{40\mid20}$ with the refined phase and weight but original selection indicator, and $c_{40}$ with all inputs refined. The differences $c_{40\mid20}-c_{20}$ and $c_{40}-c_{40\mid20}$ add as complex numbers. Their magnitudes need not add.

For [548,864 inner-annulus rays](results/radial_inner.json), the maximum individual phase change is $1.06\times10^{-4}$ rad. The relative weight change stays below $2.82\times10^{-11}$. No crossing count changes, but 22 source-window decisions change. The largest pooled change across the two harmonics and both transmissions is $6.46\times10^{-5}$ with the mask held fixed, $2.40\times10^{-4}$ from updating the mask, and $1.77\times10^{-4}$ for the combined effect (rounded upward). The largest single-randomization combined change is $0.00159$. These are empirical sensitivities at $p=14$. They do not give a uniform radial error bound on all fine rays.

The [legacy control](control.py) reproduces a Stage 44 calculation on the historical seed 7919 at $p=16$. This control is excluded from the new randomizations. The nested accumulator and a fresh invocation of the original Stage 44 program agree on the same host within $6\times10^{-16}$ in each complex coefficient. Against the historical file, the largest coefficient difference is $2.25\times10^{-5}$ in the complex plane and the largest magnitude difference is below $3.4\times10^{-8}$. [Control diagnostics](results/legacy_control.json)

The [broad](results/radial_broad.json) and [narrow](results/radial_narrow.json) radial checks have 11 and 6 mask flips per 274,432 rays, respectively. Over all three annuli, 39 out of 1,097,728 tested rays change their source selection. The maximum phase change reaches $1.172\times10^{-4}$ rad in the broad annulus. The previous selected-ray diagnostic of $1.1\times10^{-4}$ rad does not apply as a global bound. The maximum net change in a pooled coefficient from this radial test is $0.000236$. The maximum terminal phase residual across the new runs is below $3.64\times10^{-11}$ half-periods. The numerical tail estimates are below $4.26\times10^{-16}G$ and doubling the sphere rule with extra label nodes changes the reference denominator by less than $6.8\times10^{-14}$ in relative terms.

## Design

We use the geometry of [Table V](../../manuscript/main.tex) at $s=2$, $\tau_{\rm edge}=0.45$, $n=40960$. The radial weight is $W=1$. The source window has longitude center $0.70$ and half-width $0.30$ rad. The model describes a geometric response with constant transmission per intervening crossing. It includes no spectral or fluid emission model.

We keep the [Stage 44 geodesic and crossing routines](../stage44/disk.py), independently randomize the sampling and accumulate all resolutions from nested prefixes. Each randomization uses three independently scrambled two-dimensional Sobol nets, one in each interval $[0,0.025]$, $[0.025,\sqrt{12}]$, $[\sqrt{12},6]$ of $u=\sqrt{z_e}$. The second coordinate is $\mathcal{Y}(R)$ of Eq. (47). A central power $p$ corresponds to $2^{p-6},2^p,2^{p-5}$ points per sign across the three strata. The signs and all transmissions use the same points. This pairing belongs to the estimator. It does not increase the number of independent randomizations.

| Annulus in units of $M$ | Transmission | New randomizations | Central powers |
| --- | --- | ---: | --- |
| Inner $[1.24,10]$ | $1,1/2$ | 16 | 14, 16, 18, 19, 20 |
| Broad $[3,18]$ | $1$ | 8 | 14, 16, 18, 19 |
| Narrow $[9.5,10.5]$ | $1$ | 8 | 14, 16, 18, 19 |

The [sampling script](resample.py) uses NumPy seed sequences rooted at 47092603, 47092604 and 47092605, respectively. The stratum seeds add $0,101,202$ to each base seed. All are distinct and disjoint from the original runs based on 5081 and 7919. The saved files record the actual integers. The coarsest grid also uses 40 radial quadrature nodes alongside the usual 20.

## Estimation and limitations

For randomization $r$, let $D_r$ denote the selected area divided by the common numerical reference area $G$. Let $Q_{mr}$ denote the integral with an additional factor $e^{im\chi}$, also divided by $G$. Pool the complex sums first,

$$
\widehat D=\frac{1}{K}\sum_{r=1}^K D_r,\qquad
\widehat Q_m=\frac{1}{K}\sum_{r=1}^K Q_{mr},\qquad
\widehat c_m=\frac{\widehat Q_m}{\widehat D}.
$$

Here $|Q_m|$ measures the unnormalized harmonic in units of $G$. The modulus of the pooled coefficient and the mean of the individual moduli are different estimators. We use the former throughout. For every scalar estimand $h$, including nonlinear contrasts, the reported sampling standard error is

$$
\operatorname{SE}_{\rm J}(h)=
\left[\frac{K-1}{K}\sum_r (h_{(-r)}-\overline h_{(-)})^2\right]^{1/2}.
$$

Deleting randomization $r$ removes all its contributions together, retaining pairing across transmissions and resolutions. The [analysis](analyze.py) computes the same error for the last resolution change. Individual sensitivities use $t_{K-1,0.975}\operatorname{SE}_{\rm J}$, with an additional percentile bootstrap using 32,768 draws of $K$ complete randomizations with replacement. These are approximate pointwise sampling diagnostics. They carry no simultaneous coverage or deterministic guarantee. The full [estimates](results/estimates.json) include complex components, magnitudes, sampling errors, matched changes, jackknife bias estimates and bootstrap quantiles.

The denominator uses the dense common sphere quadrature with $(64,12,40)$ nodes. This denominator cancels from normalized coefficients and their paired ratios. Both the denominator refinement and the positive numerical tail beyond $z_e=36$ are separate checks. The inverse-slope approximation, clipping at the edge of the angular mask, numerical phase accuracy and common geodesic routines can introduce systematic errors shared by the scrambles. In particular, agreement across randomizations cannot validate a common deterministic error.

## Files and replay

The archived moments are split by annulus into [inner](results/scrambles.json), [broad](results/broad.json) and [narrow](results/narrow.json) files. Each saves the scaled area, unnormalized real and imaginary moments and selected counts. Divide each moment by the common dense sphere value in the metadata before forming the area or $Q_m$ in units of $G$.

From the repository root, use the [pinned dependencies](../../reproducibility/requirements.txt). For a fresh run choose an empty output directory. The sampling command accepts `--resume` for interrupted runs and saves complete randomizations in seed order. Keep assertions enabled.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage47/resample.py --workers 3 --output tmp/disk47
python3.12 -B research/stage47/analyze.py --input tmp/disk47 --output tmp/disk47/estimates.json
python3.12 -B research/stage47/check_radial.py --workers 3 --directory tmp/disk47
python3.12 -B research/stage47/control.py --output tmp/disk47/legacy_control.json
~~~

To reanalyze the saved scrambles without tracing new rays, run `python3.12 -B research/stage47/analyze.py` alone. Small platform-dependent differences in long phase integrations can move samples very near a source boundary.
