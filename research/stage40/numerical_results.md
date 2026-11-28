# Finite-spin checks of the moving-edge timing law

The replay uses $s=2$, the reference endpoints, both observed polar signs, and the exact event-bin width intervals. It covers two paths from Stage 37, $L=b^{-1}$ and $\tau_{\rm edge}=b^2L^{3/2}=0.45$. Each of the six scenes is evaluated with 8 and 16 label nodes per panel, 6 and 8 width nodes, and 120 and 176 radial nodes, respectively. Both lapse integrals use the actual width and turning radius. The time and azimuth deficits are centered on the independently evaluated spherical half-period lapses at the respective finite-spin edge. [Replay code](reproduce.py) · [Raw weighted rays](results/ray_samples.csv.gz) · [Both resolutions and CDF samples](results/timing.json)

## Time and screen position

The limit prediction is $D_t=8+4(\beta/B_e)^2$ with variance $1/2$ for the Gaussian screen coordinate. The limiting time deficit has mean 10 and standard deviation $\sqrt{8}$. The values in this table are from the finer resolution. RMS residuals are weighted by the exact observer solid-angle Jacobian at the sampled rays.

| Path | $n$ | Mean $D_t$ | SD of $D_t$ | RMS time parabola residual | RMS with finite spherical intercept and slope |
| --- | ---: | ---: | ---: | ---: | ---: |
| $L=b^{-1}$ | 160 | 9.40655 | 2.55211 | 1.29648 | 1.00470 |
| $L=b^{-1}$ | 640 | 9.70489 | 2.68151 | 0.63257 | 0.49097 |
| $L=b^{-1}$ | 2560 | 9.84955 | 2.75297 | 0.31566 | 0.24323 |
| $\tau_{\rm edge}=0.45$ | 160 | 9.10981 | 2.72361 | 1.30203 | 0.74911 |
| $\tau_{\rm edge}=0.45$ | 640 | 9.50092 | 2.78657 | 0.68226 | 0.38020 |
| $\tau_{\rm edge}=0.45$ | 2560 | 9.69419 | 2.81179 | 0.39647 | 0.21503 |

The last column uses the actual radial label and the slope $-x_e^{3/2}\tau_\kappa'(x_e)/\gamma_\kappa'(x_e)$. Its intercept is the dimensionless spherical two-leg integral with the saddle-value kernel subtracted, evaluated at $x_e$ and with the physical endpoints. At $\tau_{\rm edge}=0.45$, $n=2560$, the finite intercept and slope are 7.68102 and 4.00991. The finite-linearization CDF has a maximum discrepancy of 0.0982 from the Gamma law on the sampled grid, compared with 0.2715 using $(D_t-8)/4$. In particular about 27.15% of the geometric weight at this finite scene has $D_t<8$. The limiting time endpoint is a poor finite truncation there. The sharp onset of the limiting CDF makes this comparison more sensitive than the variance or mean. The figure shows this effect and the time contrast resolved in signed screen bins.

![Finite screen-resolved timing and arrival CDF at the moving edge](results/edge_timing.png)

The normalization using the spherical orbit at the **same** ray label but omitting the radial excursion fails at leading order. At $n=2560$, retaining only the label slope would remove the constant that accounts for most of the finite deficit near the screen center. The actual azimuth deficit also approaches its predicted parabola. At that order its RMS residual is 0.1574 on the overlap path and 0.1904 on the $\tau_{\rm edge}=0.45$ path.

## Timing center on the inclination matching scale

The independently integrated angular factors give $d_t=7.45683585686$ and $d_\phi=2.64732818272$. Their combination $d_t-2d_\phi=2.16217949143$ agrees with the separately computed co-rotating coefficient of Stage 32. At $\tau_{\rm edge}=0.45$, $n=2560$, the predicted scaled center differences $s\tau_{\rm edge}(d_t,d_\phi)$ are $(6.71115,2.38260)$ and the actual differences between the exact and lowest-order spherical centers are $(6.72438,2.38376)$. In particular the order-one timing shift exceeds the limiting standard deviation of the scaled time law on this path. On $L=b^{-1}$ the time center shift decreases from 1.67565 to 0.41698 as $n$ grows from 160 to 2560. [Timing-center derivation](edge_lapses.md#when-the-lowest-order-timing-center-needs-correction)

## Independent calculation and evidence limits

- The second calculation recomputes the conserved quantities and exterior turn from the original unexpanded Kerr radial potential at 82–254 decimal digits for three selected rays. It integrates time and azimuth separately with mpmath, uses direct polar-amplitude integration, and recovers all three integer counts. The largest absolute lapse difference after multiplication by $x_e^{3/2}$ is $8.47\times10^{-10}$. [Independent implementation](independent_check.py) · [Selected raw rays and comparisons](results/independent_rays.json)
- Between the two resolutions, the largest change in the RMS time parabola residual is $2.38\times10^{-6}$. The finer solid angles differ from the corresponding Stage 37 table by at most $8.0\times10^{-9}$ relative. Bin endpoint residuals are at most $4.55\times10^{-12}$ in half-period units. Stage 37 bounds omitted mass below the shared width floor $10^{-230}$ by $10^{-229}$ sr for these paths. Many far label evaluations at the smallest spin fall below that floor. The floor is charged by area rather than by assuming those labels never occur. [Stage 37 floor argument](../stage37/negative_matching.md)
- Finite CDF discrepancies are evaluated on the archived common grid, and quadrature differences and point checks are numerical diagnostics. Stage 39’s rigorous area and screen-probability certificate supplies no finite lapse enclosure. The new theorem has a weak-limit conclusion, and the agreement of sample moments with moments of the limiting law serves as a numerical check. A finite-time rate, a localized-flash result, and an intensity autocorrelation are open.
