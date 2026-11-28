# Numerical checks of full radial coherence

At $s=2$ on the $\tau_{\rm edge}=0.45$ sequence, the exact geodesic solver fixes the source latitude first and inverts the terminal polar clock. It uses a strip of width $x_e$ about the equator, both screen signs and a longitude window of half-width $0.30$ rad. The comparison uses the actual circular receiver. The narrow width is solved from the original Kerr event clock rather than inferred from a limiting pulse train. The sky weight uses the exact impact Jacobian and the finite-difference clock inverse at fixed radial anchor. The reported numerical domain is $0.025^2\le z_e\le12$ in the physical anchor, and the moving fold relabeling has negligible effect on these particular evaluated rays. [Replay](replay.py) · [Harmonics, histograms and sampled exact phases](results/coherence.json)

| Polar order | First harmonic magnitude, localized source | First harmonic magnitude, uniform longitude | Numerical branch separation in $D$ |
| ---: | ---: | ---: | ---: |
| 160 | 0.8347–0.8370 | 0.0299 | 2.24137 |
| 640 | 0.8400–0.8438 | 0.0060–0.0065 | 2.19302 |
| 2560 | 0.8404–0.8447 | 0.0037–0.0063 | 2.17433 |
| Moving-edge limit | 0.84462 | 0 | 2.16218 |

The displayed finite spans are the two values from independent scrambled Sobol sequences of $2^{14}$ points per sign, evaluated with 160 radial nodes. The lower-resolution $2^{11}$ runs with 112 radial nodes remain archived. Longitude selection in the $n=2560$ strip retains about 9.16–9.51% of its compact solid angle, compared with the limiting duty cycle $0.30/\pi\simeq9.55\%$. The temporal harmonic remains large after radial integration precisely when the source has a longitude harmonic. The predicted complex phase is approached more slowly than the magnitude. At $n=2560$ the two finite means of $D-nH_\kappa(x_e)-J_*$ are $-1.85035$ and $0.32398$. Their common finite displacement shifts the measured phase, while the difference determines how the signs interfere. The within-sign standard deviation of this gap is about $0.101$ on the numerical domain.

The null-action endpoint relation provides a separate check on the mechanism. At fixed source equator, for each sign and three radial labels in each finite scene, the numerical difference of exact two-leg time and azimuth lapses agrees with $\Delta D=(\ell-2)\Delta(\Delta\phi)$ evaluated with the midpoint impact to relative error below $3.19\times10^{-8}$ for the chosen secants. This compares a propagation calculation with an endpoint law. Polar root residuals in the main replay are below $9.1\times10^{-13}$ half-periods. [Endpoint check](check_fermat.py) · [Endpoint data](results/fermat_checks.json)

The finite values are numerical diagnostics. The sharp longitude window is resolved by sampling, the near endpoint and far tail are truncated numerically, and the reported spans are neither error intervals nor detection forecasts. The separate proof bounds the selected omitted shell relative to $x_eG_{\kappa,n}$. [Full-shell theorem](coherence.md) · [Article Fig. 7](figures/07-thin-flash-coherence.pdf)
