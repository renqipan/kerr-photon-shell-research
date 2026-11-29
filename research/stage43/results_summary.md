# Finite-spin validation for the referee revision

All runs use $R_s=10M$, $R_o=30M$, the outward impact tube, and both polar signs. The new comparisons keep the actual integer order and set $b=s/n$. Refinement differences measure numerical resolution sensitivity. The two benchmark area intervals and the outer strip bound at $n=2560$ use outward arithmetic. [Proof estimates](relative_inversion.md) · [Reproduction](reproduction.md)

## Inclination and order

At $s=2$ the critical scan takes $\nu=-3,-1,0,1,3$ at $n=20,80,320$, with a $60^\circ$ control at each spin. At $b=0.025$ the scan adds $\nu=\pm1$ at $s=1,4$. All 22 scenes use two ray resolutions. The ratios $G/[b^6C(s,\nu)]$ across the five offsets span $0.6507$–$0.7455$, $0.8852$–$0.9216$, and $0.9674$–$0.9793$ as $n$ increases. The regular controls $G/[b^7C_{\rm ord}(s,60^\circ)]$ are $0.6650$, $0.8991$, and $0.9735$. The largest fractional area change on refinement is $3.90\times10^{-6}$. The original 36 scenes have separate per-scene quadrature differences and errors for the leading, endpoint-shifted, and fixed-spin predictions. [New scenes](results/crossover.json) · [Original scenes](../stage34/results/geometry.json)

At the critical benchmark the cubic model gives $C(2,0)=0.0214923937$ and $b^6 C(2+bB_R,0)=1.5350304\times10^{-8}$ sr at $b=0.1$. The independent exact event-bin quadrature gives $G=1.60219513\times10^{-8}$ sr.

## Moving edge and timing

At $s=2$, $\tau_{\rm edge}=0.45$, the numerical kernel stores $v=\log w$ and solves for $(r_t-r_c)/\sqrt w$. It forms the positive radial quotient with $\log\mathcal R'(r_t)$ and sums relative weights. Both phase boundaries are computed by exact radial-clock inversion. The fixed-fold anchor drift is below double precision on this sequence. An independent 55-digit calculation integrates time and azimuth separately. At $n=40960$ a representative ray has $\log_{10} w=-1214.91$ and $\log_{10}(r_t-r_c)=-607.46$. Its azimuth and co-rotating gap agree to $1.5\times10^{-8}$ and $1.1\times10^{-10}$ respectively. [Log-width quadrature](edge.py) · [Precision checks](results/precision.json)

| $n$ | $\log G$ in sr | $\log[G/(b^6C)]$ | $100(G/G_{\rm edge}-1)$ | $100(G/G_{\rm fe}-1)$ |
| ---: | ---: | ---: | ---: | ---: |
| 640 | $-189.3600$ | $0.02820$ | $-18.70$ | $1.628$ |
| 2560 | $-457.1966$ | $0.10210$ | $-13.19$ | $0.645$ |
| 10240 | $-1127.2999$ | $0.15329$ | $-8.92$ | $0.257$ |
| 40960 | $-2811.0245$ | $0.18740$ | $-5.88$ | $0.102$ |

The predicted limiting logarithmic ratio is $0.24882$. The comparison evaluates the deep tail of $C$ after extracting its common exponential. $G_{\rm edge}$ keeps the finite-spin exponent and uses the limiting prefactor. $G_{\rm fe}$ includes the exact spherical intercept, sky density at the edge, and finite widths of the two phase bins. Area refinement changes the logarithmic areas by at most $1.4\times10^{-12}$. The independent outward interval at $n=2560$ contains the direct quadrature. [Numerical areas and resolutions](results/timing.json)

The spherical time per half-period is $\tau_\kappa(x)=T_c K_t^c(r_c)+\int_{\theta_-}^{\theta_+} A_t^c/\sqrt{\Theta_c}\,d\theta$. The finite intercept $I_e$ is $x_e^{3/2}$ times the two-leg integral of $K_t^c(r_c)-K_t^c(r)$ against the spherical radial measure. The finite slope is $B_t=-x_e^{3/2}\tau_\kappa'(x_e)/\gamma_\kappa'(x_e)$. Both come from the spherical anchor and endpoint radii before the ray times are integrated. At $n=2560$ they give $7.6810220$ and $4.0099055$.

| $n$ | Weight with $D_t<8$ | Max sampled CDF difference, $(D_t-8)/4$ | Max sampled CDF difference, $(D_t-I_e)/B_t$ |
| ---: | ---: | ---: | ---: |
| 640 | $0.343$ | $0.343$ | $0.115$ |
| 2560 | $0.274$ | $0.274$ | $0.098$ |
| 10240 | $0.222$ | $0.222$ | $0.081$ |
| 40960 | $0.179$ | $0.179$ | $0.066$ |

The CDF comparison uses 551 thresholds on $[-0.5,5]$. The largest sampled change on refinement is $0.0030$. The refined fraction below onset at $n=2560$ updates the earlier grid estimate of $0.2715$. [CDF and screen quantiles](results/timing.json)

## Complex harmonics of an extended strip

Use a simultaneous flash in Boyer–Lindquist time, a latitude width $x_e$, initial receiver longitude zero, and a circular ZAMO. Alongside uniform longitude the localized profile has center $0.70$ rad and half-width $0.30$ rad. The quadrature solves the terminal-latitude condition and integrates $u=\sqrt{z_e}$ over $[0,0.025]$, $[0.025,\sqrt{12}]$, and $[\sqrt{12},6]$ for each sign. Every ray uses the same gap center $nH_\kappa(x_e)+J_*$. The limit for the shifted profile is $\mathrm{sinc}(0.30m)\cos(mH_*/4)e^{-0.70im}$. The table averages the two large scrambles.

| $n$ | First harmonic | Second harmonic |
| ---: | ---: | ---: |
| 640 | $0.1500-0.8273i$ | $-0.4251-0.1116i$ |
| 2560 | $0.3579-0.7638i$ | $-0.3020-0.3233i$ |
| 10240 | $0.4744-0.6977i$ | $-0.1762-0.4042i$ |
| 40960 | $0.5387-0.6494i$ | $-0.0946-0.4302i$ |
| Limit | $0.6460-0.5441i$ | $0.0752-0.4362i$ |

The first-harmonic magnitude is already close to $0.84462$. The phases retain appreciable finite-order offsets. At $n=2560$ the old radial window excludes about $2.80\%$ of the uniform strip and $4.6$–$4.7\%$ of the shifted longitude selection, based on the extended numerical integral. Both end strata contribute to the new integral. The outward calculation gives $G(z_e>36)<2.28\times10^{-16}G_{\rm fe}$ at $n=2560$. The same absolute bound covers omitted selected area and each omitted numerator for $0\le f\le1$. With true retained strip area $A_{\rm in}$ the change in a normalized harmonic is at most $2(2.28\times10^{-16}G_{\rm fe})/A_{\rm in}$. Substituting the numerical $A_{\rm in}$ indicates a truncation effect around $2\times10^{-12}$ for the shifted window. The other three orders have floating positive area-tail integrations.

The larger scrambles use $2^{17}$ bulk points per sign and two seeds, alongside a $2^{15}$ replay. The end strata have separate draws. The maximum terminal residual is below $3\times10^{-11}$ half-periods. Doubling the radial rule in fixed-ray checks changes the phase by at most $1.1\times10^{-4}$ rad and relative weight by less than $3\times10^{-11}$. Central width differences check the inverse clock slope used in the weight. These tests address the ray evaluation separately from sampling a longitude window. [Complex coefficients and error diagnostics](results/strip.json) · [Outward tail](results/strip_tail.json)

## Outward budgets

The critical audit reassembles 32,768 positive strips, 98,304 stored strict phase exclusions and 256 radial tail boxes. The main chart is $0\le Z\le24$, with outside area at most $2.997\times10^{-16}$ sr. The cap assembly uses its tighter complement bound, direct strips and the original main variation bound. Its replay preserves the printed outward interval $[2.789957\%,5.000991\%]$ with Arb rounding differences in the last serialized digits. The moving-edge calculation freshly evaluates the spherical, period, endpoint, and width guards, the 9,152 integration cells and the far width bound at 264 bits. Its full area is in $[2.76625,2.76796]\times10^{-199}$ sr. [Critical audit and interval components](results/audit.json) · [Moving-edge outward budget](../stage39/results/finite_certificate.json)
