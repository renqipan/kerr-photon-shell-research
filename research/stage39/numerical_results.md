# Stage 39 verification and finite results

## Source mask and the normalized time law

The replay solves the exact two width boundaries at each fold label and includes both polar signs. It uses the unaveraged cap indicator at the actual emission position. The off-equator cap is centered at latitude 0.35 and physical azimuth 0.6 with radius 0.28. Each of the three spins has three complete quadrature resolutions. The sampled finite domain is the declared near fold up to $X_{\max}=14$ in the model label, not a finite-spin full-shell enclosure. The model comparison integrates the same limiting fold. [Direct replay](diagnostics.py) · [Raw statistics and CDF samples](results/source_time.json)

| $b$ | $n$ | Equatorial cap fraction | Equatorial cap mean shift in $\kappa\Delta t/M$ | Off-equator cap mean shift |
|---:|---:|---:|---:|---:|
| 0.10 | 20 | 3.86688% | 0.01918 | 0.03771 |
| 0.05 | 40 | 3.89959% | 0.00342 | 0.00786 |
| 0.025 | 80 | 3.91907% | 0.00070 | 0.00453 |

These are the finest resolutions. The equatorial cap CDF separation on the common sample thresholds decreases from 3.576 to 0.844 percentage points. The continuous weight $f=0.5+0.4\cos\theta_s$ gives mean shifts $0.013752$, $0.0034655$, and $0.00086985$. The ratios of those three shifts to $b^2$ are approximately 1.375, 1.386, and 1.392. This is a diagnostic pattern. No second-order product-rate theorem is claimed. The intermediate quadrature can miss enough phase intervals to reverse the estimated sign of a small cap mean shift. Both finer and coarser records are kept because resolving the oscillatory mask is harder than resolving the unweighted area. CDF discrepancies refer to the sampled thresholds.

## Signed screen at the negative edge

The independent Stage 34 screen solver recomputes both visible edges, event widths and actual ray impacts for six Stage 37 scenes, with two refinements per scene. Final areas match the Stage 37 comparators to about $8.1\times10^{-9}$ relative across these six scenes. For the path $\tau=0.45$, the variances in $\beta/B_e$ are 0.53468, 0.51287 and 0.50502 at $n=160,640,2560$, approaching $1/2$. The positive sign fractions are 39.46%, 43.26% and 45.73%. The finite skew is visible even when the variance is close to its limit. On the overlap path $L=b^{-1}$, the finest variances are 0.57582, 0.53748 and 0.51871. All finite statistics here are direct quadrature diagnostics. [Signed-screen calculations](results/gaussian_screen.json) · [CDF figure](results/joint_diagnostics.png)

## Outward finite-spin certificates

At $b=1/1280$, $n=2560$, $\tau=0.45$, the full-shell area satisfies

$$
2.76625\times10^{-199}<G_n<2.76796\times10^{-199}\ \mathrm{sr},
\qquad
1.006139< G_n/G_{\rm fe}<1.006761.
$$

The independent Stage 37 result is $2.76710499\times10^{-199}$ sr. The following budgets are relative to $G_{\rm fe}$ where applicable.

| Component | Outward bound at the representative scene |
|---|---:|
| Finite intercept ratio $A_0(x_e)/(64x_e^2)$ | $[0.8541920,0.8541922]$ |
| Uniform log intercept residual | $<1.21\times10^{-8}$, budgeted at $10^{-6}$ |
| Event-bin relative factor from reserved intercept error | $[0.99997998,1.00002002]$ |
| Event-bin relative factor from additional period, drift and phase error | $[0.999999979,1.000000021]$ |
| Ideal finite Laplace core over the frozen edge integral | $[1.0061600,1.0067397]$ |
| Near tail beyond the Laplace core | $<3.27\times10^{-8}$ |
| Far shell | $<5.72\times10^{-198}$ |

At this spin and order the same proof gives the uniform window $0.449\le\tau\le0.451$ with $G_n/G_{\rm fe}\in[0.9830,1.0305]$. The finite intercept adjustment is substantial at the point. Replacing it by $64x_e^2$ loses this correction. Once the finite factors are retained, the residual area shift at the point comes predominantly from freezing the radial Laplace factors.

The finite signed profile has certified $P(\beta>0)\in[0.45702,0.45760]$ and $P(|\beta|/B_e\le1)\in[0.83912,0.84025]$. The limiting values are $1/2$ and $\operatorname{erf}(1)\simeq0.84270$. The probability diagnostics make clear how different aspects of the finite profile approach the limit at different speeds. The certified area scale is very small and the window is specific to the requested mathematical comparison. [Full error proof](finite_error.md) · [Outward Arb output](results/finite_certificate.json)

Three separately evaluated intercept checks use the original unexpanded Kerr radial potential at 250-digit precision for the turn, followed by a high-precision regularized quadrature. They fall inside the analytic intercept envelope. Their residuals near the root stopping tolerance are not estimates of the physical error at that smaller scale. [Independent clock checks](results/clock_spotchecks.json)

## Recovery and scope record

The first diagnostic entry point imported a historical module named reproduce from the wrong stage. It was replaced by an explicit spherical-rate calculation. The first outward guard used $h(1+2/x)$ without cancelling the correlated factors of $x$ and failed the strict lower for the folded derivative. Rewriting it algebraically as $(1+\zeta)(2+x)$ made the guard succeed. The first incomplete-elliptic call used an incompatible method signature, corrected to the explicit two-argument function. The coarse finite certificate gave $G_n/G_{\rm fe}\in[0.99717,1.01586]$, with the lower side unable to resolve the sign of the finite correction. Refining the outward Laplace cells resolved it. The certificates do not imply the same precision at another spin, another order, or for a fixed source shrinking with spin.
