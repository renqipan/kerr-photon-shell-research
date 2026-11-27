# WP2 numerical results and limitations

The model grid contains 1,650 points at ten orders between $s=0.35$ and 8. The signed inclination grid is spaced in $\operatorname{arsinh}\nu$. Peak searches use a broader bracket than the figure and report the maximal sampled feature and two half-height crossings. The model inputs outside $1\le s\le6$ and $|\nu|\le1$ do not carry the Stage 28 effective relative error for the physical area. [Grid](results/model_grid.csv) · [Peaks](results/peaks.csv) · [Figure](results/crossover.png)

| $s$ | Model $\nu_{\rm peak}$ | Model full width at half maximum in $\nu$ |
|---:|---:|---:|
| 0.5 | 46.0603 | 158.529 |
| 1 | 9.44836 | 29.8060 |
| 2 | 1.17994 | 6.45581 |
| 4 | −0.0840145 | 2.35973 |
| 8 | −0.335764 | 1.28119 |

The large-$s$ model profile gives $\nu_*=-0.58624433$, $\sqrt s(\nu_p-\nu_*)\to0.49085231$, and $\sqrt s\,\mathrm{FWHM}_\nu\to3.04558226$. At $s=64$ the corresponding scaled numerical values are 0.53589 and 3.07830. At $s=2$, $D_+=0.03337713$. The coefficient divided by its positive leading law is within $7\times10^{-5}$ of one at $\nu=1600$, and divided by its negative leading law it is 1.023998 at $\nu=-400$. These are model calculations. [Asymptotic ratios](results/asymptotics.csv) · [Profile and independent checks](results/checks.json)

The exact-width kernel was compared at eight arguments to independently differentiated 46-digit positive quadratures. The largest pointwise relative difference was $5.4\times10^{-15}$. Four centered differences of the cumulative coefficient agreed with the analytic event coefficient to within $9\times10^{-10}$ in relative value. Doubling the fold quadrature nodes from 180 to 360 at seven arguments produced a largest relative change below $8\times10^{-9}$. These are numerical diagnostics of the implementation. The exponential tail estimates, positivity and regularity follow from the analytic argument. [Kernel and refinement checks](results/checks.json) · [Proof](crossover_theory.md)

## Finite-spin folded cores

All comparisons use the actual Kerr phase boundaries for exact integer order with $s=2$. The integral is over $0\le Z\le\sqrt{g(14)+c_i\nu}$ and includes both signs and the full event bin in width. The proposal width is based on the model but the endpoints solve the exact clock condition and exact fold relation. The no-derivative width integration of the screen measure is an independent check of the coarea implementation. The maximum pointwise scaled clock residual was below $7.6\times10^{-14}$ and the last quadrature refinement changes were below $3\times10^{-5}$. At most 0.230% of the model coefficient lies above the comparison cutoff in these records. There is no such numerical estimate for the actual uncomputed finite-spin complement.

For $\nu=0$, the finite/core-model differences at $b=0.05,0.025,0.0125$ are −14.58%, −7.84%, and −4.07%. For the physical overlap sequence $\nu=0.2/b$, the finite core divided by the positive-side asymptote tends toward one across the tested values:

| $b$ | $\nu$ | Ratio to $b^6D_+(2)/\sqrt{\nu}$ |
|---:|---:|---:|
| 0.05 | 4 | 0.88835 |
| 0.025 | 8 | 0.92603 |
| 0.0125 | 16 | 0.95775 |
| 0.00625 | 32 | 0.97756 |
| 0.003125 | 64 | 0.98834 |

Changing $R_s$ from 10 to 15 changed the core/model ratio by at most 0.68% in the tested cases. Changing $R_o$ from 30 to 60, and dividing by the corresponding model sky factor, changed that ratio by at most 0.34%. Both head-to-head effects were smaller at $b=0.0125$ than at $b=0.05$. Replacing the reference displacement by fixed-$q$ outward displacement changed the area by less than $3\times10^{-12}$ in the four paired cores. The computed widths were below all three fixed cutoffs 0.003, 0.01, and 0.03, so the compared cores are unaffected by these cutoffs. These are radius and band-convention sensitivity tests with specified endpoints and label boundaries. The physical matching proof uses the reference geometry. [All 27 rows](results/finite_comparisons.csv)

At fixed inclinations $35^\circ$ and $42^\circ$, 12 exact event-boundary timings check the exponential width rate at two strictly visible radial labels per angle and three integer orders. The reciprocal negative clock derivative approaches the local $\gamma_0(x)$ and $-\log w/n$ approaches the same value with the finite intercept divided by $n$. These are local clock diagnostics. The fixed-angle integrated rate follows from the upper and lower screen estimates. [Clock rows](results/subcritical_clock.csv) · [Integrated log-rate proof](subcritical.md)

## Failures retained

- The inverse-power candidate $C\propto\nu^{-1}$ fails by the analytic positive-side limit.
- The initial finite fold bracket based on a fixed multiplicative neighborhood of the model anchor failed for the broad offset scan. The replay expands the bracket within the chosen near-label interval and requires opposite signs before solving.
- Using the same 24/48 fold-label nodes in all finite-spin cases failed the refinement target. The largest initial change was 8.63%. The final records retain that change and increase to at most 384 nodes. Clock residuals alone would not detect this missed narrow peak at large positive offset.
- Large $s$ in the model, alternative radii and bands, and growing negative physical offsets do not have an extended finite-spin relative error certificate from these tests. The negative-side model and fixed-angle logarithmic theorem have separate domains.
