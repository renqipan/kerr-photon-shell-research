# WP5 finite-spin results

> Historical run. The [Stage 45 revision](../stage45/revision.md) supersedes the fixed-spin predictions below. The updated [geometry data](results/geometry.json) give $+8.88\%$ at $60^\circ$, $\kappa=10^{-7}$ and $n=431$. Ray areas and historical timing fields are unchanged.

The independent solver reproduces the principal $\kappa=10^{-3}$, $n=20$ critical area $G_n=1.60219513\times10^{-8}$ sr. The older central estimate is $1.60219512\times10^{-8}$ sr and the [Stage 28 geometry enclosure](../stage28/case_precision.md) has radius $0.4594\%$ relative to its midpoint. The ordinary $60^\circ$ counterpart gives $4.86626386\times10^{-9}$ sr, inside the prior 103-case ledger interval. The former Stage 9 main-domain estimate for that case is $4.86615245\times10^{-9}$ sr.

![Finite-spin area collapse, model residuals and subcritical rate](results/finite_spin.png)

The replay has 36 finite-spin rows. The collapse plots use actual integer $s=nb$, with three critical sequences and an ordinary sequence around $s=2$. The plot bars indicate the change between the two finest radial and label quadratures. That change is below $0.5\%$ throughout the 36 rows and is much smaller in the principal geometry cases. These differences quantify numerical resolution on the sampled branch structure. They are not interval error bounds for every case. The geometry scans found at most one admissible width interval per sampled label and sign, with no sampled monotonicity reversals. The largest checked event-boundary clock residual is about $3.4\times10^{-11}$ turns. The source replay and the [original-potential checks](results/precision.json) independently verify integer counts.

## Prediction errors and scope

The table uses $({\rm prediction}/G_n)-1$. For the shifted model $B_R=0.9340943830\ldots$ at $R_s=10$ and $R_o=30$. All predictions are computed before comparison to the exact area. [Analytic correction](first_correction.md) · [All estimates and per-row timings](results/geometry.json)

| Family | $\kappa$ or spin | $n$ | Leading joint | Shifted joint | Fixed-spin logarithm |
|---|---:|---:|---:|---:|---:|
| Critical | $10^{-3}$ | 20 | $+34.14\%$ | $-4.19\%$ | $+6.45\%$ |
| Ordinary $60^\circ$ | $10^{-3}$ | 20 | $+50.38\%$ | $-1.67\%$ | $+7.02\%$ |
| Critical | $10^{-7}$ | 431 | $+1.57\%$ | $-0.0100\%$ | $+7.37\%$ |
| Ordinary $60^\circ$ | $10^{-7}$ | 431 | $+2.01\%$ | $-0.00281\%$ | $+16.41\%$ |
| Critical | $10^{-3}$ | 30 | $+34.41\%$ | $-3.59\%$ | $+0.61\%$ |
| Subcritical $42^\circ$ | $10^{-2}$ | 9 | — | — | $-0.90\%$ |
| Subcritical $42^\circ$ | $10^{-3}$ | 20 | — | — | $-0.00019\%$ |
| Critical | $a/M=0.99$ | 4 | $+185.25\%$ | $-49.53\%$ | $-0.29\%$ |
| Critical | $a/M=0.998$ | 2 | $+112298\%$ | $+11062\%$ | $+0.71\%$ |

The endpoint correction improves the leading joint estimate in the near-extremal sequences, including the principal areas. The fixed-spin approximation remains competitive at the larger sampled order, and is highly accurate in the fixed subcritical sequence as its widths shrink. For $42^\circ$, $-\log G_n/n$ decreases from $1.62464$ to $0.94398$ over the five tested spins, approaching $\Gamma_i=0.90164267\ldots$. The $a/M=0.998$ low-order row has $s\simeq0.797$ and the width ceiling cuts the event. The errors there expose the failure of extrapolating the joint expansion to that region. In the six matched-order moderate-spin cases the corrected joint estimates still miss several areas by tens of percent. These comparisons give an empirical separation of regimes with the same finite ray geometry.

Per-case wall times are archived for the run on the shared environment. Geometry integrations take seconds to tens of seconds per high-resolution comparison. The model calculations typically take milliseconds because they use one-dimensional radial-label quadrature and omit the iterative exact event-boundary solve.

## Direct cap fractions

For both polar signs and each selected width node, the solver uses the actual finite azimuth and polar latitude in the cap condition. It checks the integer order before accumulating the indicator. At the critical benchmark its finest replay gives cap area $6.17094\times10^{-10}$ sr and fraction $3.85155\%$. At the ordinary benchmark it gives $1.89181\times10^{-10}$ sr and $3.88759\%$. These two direct integrations use the entire sampled visibility interval, including the outer fold. [Raw cap replays](results/caps.json)

| Benchmark at $\kappa=10^{-3},\,n=20$ | Fraction at 384 width nodes | Fraction at 640 | Fraction at 1024 |
|---|---:|---:|---:|
| Critical $\nu=0$ | $3.87735\%$ | $3.84660\%$ | $3.85155\%$ |
| Ordinary $60^\circ$ | $3.81997\%$ | $3.81861\%$ | $3.88759\%$ |

Label and radial resolution also rise in these replays. The ordinary fraction still shifts by about $1.8\%$ relative between the last two runs. The spans across these grids are diagnostic, and leave the unresolved indicator-crossing error unbounded by this replay. The rigorous full-shell critical cap interval remains $[2.789957\%,5.000991\%]$, with relative midpoint radius $28.38\%$. [Full-shell cap enclosure](../stage28/results/source.json)

## Retained numerical failures

The initial radial implementation assumed the quartic was negative at the spherical anchor. The ordinary scene produced positive constants on trial widths. Bracketing the radial minimum before the outer root resolved this case. At smaller spin the first four visibility-edge Newton updates were also insufficient on the full trial-width mesh. Increasing the iteration budget and explicitly checking both residuals and edge ordering resolved those checks. The resulting numerical areas retain the low-order ceiling-clipped row and the source indicator drift in the table above.
