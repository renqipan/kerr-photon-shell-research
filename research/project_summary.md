# Near-extremal Kerr photon rings

**Research summary through Stage 45 · 21 December 2026**

The [Stage 45 revision](stage45/revision.md) records the corrected fixed-spin quadrature, the extremal comparison at the same inclination, the angular endpoint estimate and the disk sampling test. The [reproduction instructions](../reproducibility/README.md) apply to the revised manuscript.

**Working title**

*Nonuniform Near-Extremal Limits of High-Order Kerr Photon Rings: Critical Inclination, Scaling Laws, and Source Selection*

The project asks how much of a finite observer’s sky is occupied by rays of one exact high polar order as Kerr approaches extremality, and what their emission points and propagation times are. Near the critical inclination, the visibility fold enhances the solid angle by a factor of order $\kappa^{-1/3}$ relative to a fixed ordinary inclination. Below that inclination, the selected rays concentrate near a moving visibility edge. Their rescaled vertical screen coordinate is asymptotically Gaussian, and its square sets the leading delay contrast across the screen. In the critical family, a fixed source mask changes the leading solid angle by its limiting occupation probability. After normalization by that selected area, the leading distribution of propagation time is unchanged. [Roadmap](../PRD_RESEARCH_ROADMAP.md) · [Current results](../README.md)

## Physical setup and scaling

The reference geometry uses positive-energy null rays launched inward on the local sky of a zero-angular-momentum observer at $R_o=30M$. They turn outside the horizon and then meet the source sphere at $R_s=10M$. The reference band has spherical Carter label $q_c\ge0$ and normal impact displacement $0<w\le0.01$. The area $G_{\kappa,n}(i)$ is geometric solid angle in steradians and includes both observed polar signs. The order $n$ counts actual polar turning points between the endpoints, excluding launch and including arrival. Azimuthal winding, equatorial crossings, and radiative flux have their own definitions. [Conventions](stage29/conventions.md) · [Physical band and other branches](stage30/physical_band.md)

Write $a$ for the Kerr spin parameter, $\kappa=\sqrt{1-a^2/M^2}$, $b=\kappa^{1/3}$, $x=r_c/M-1$, $X=x/b^2$, and $s=nb$. In $M=E=1$ units the spherical radial potential satisfies

$$
\frac{\mathcal R''(r_c)}{2}
=4r_c\left(x+\frac{\kappa^2}{x^2}\right).
$$

The competition between the two terms puts the leading minimum at $x=2^{1/3}b^2$ and the Mino-time radial growth rate at order $b$. For lensing the corresponding exponent is $\gamma=\sqrt{\mathcal R''(r_c)/2}\,T_c$, where $T_c$ is the polar half-period. The two minima agree at leading order and differ at the next order. With $Y=(r/M-1)/b^2$, balancing the spherical radial potential and its normal displacement gives $w=b^4\delta$ and the leading radial polynomial $4[(Y-X)^2(Y+X^{-2})-\delta Y]$. The resulting scaled radial clock $J_0$ decreases with width. The root $J_0(X,\delta_s)=s$ supplies the positive event weight $W_s(X)=\delta_s/(-\partial_{\log\delta}J_0)$. Exact event inversion accounts for the full integer bin. In this scaling, the radial excursion and saddle curvature contribute at the same order, so the fixed-spin logarithmic clock and the azimuth and time kernels frozen on the spherical orbit are nonuniform. [Normal form, exact event inverse and fixed-spin comparison](stage30/normal_form.md)

## Solid angle and inclination crossover

The extremal limiting impacts give $\Theta_*(i)=3+\cos^2 i-4\cot^2 i$ and the critical angle $i_*=\arccos\sqrt{2\sqrt3-3}$. In the layer $i=i_*+b^2\nu$, use $g(X)=8X-4/X^2$ and $Z=\sqrt{g(X)+c_i\nu}$, where $c_i=\Theta_*'(i_*)>0$. The radial label and normal width contribute $b^2$ and $b^4$ to the measure. A single integer event contributes $b$, and the critical sky fold contributes $b^{-1}$. The global area powers below include estimates of the omitted physical tails. [Normal form and power counting](stage30/normal_form.md) · [Global ordinary and critical crossover theory](stage31/crossover_theory.md)

| Inclination regime | Cumulative area | One exact polar order |
| --- | ---: | ---: |
| Ordinary, on compact subsets of $(i_*,\pi/2]$ | $\kappa^2$ | $\kappa^{7/3}$ |
| Critical layer, $i=i_*+b^2\nu$ with bounded $\nu$ | $\kappa^{5/3}$ | $\kappa^2$ |

For the critical family, the leading one-order coefficient is

$$
C(s,\nu)=4S_*\int_0^\infty
W_s\!\left(g^{-1}(Z^2-c_i\nu)\right)\,dZ ,
$$

where $S_*$ is the regular one-sign observer factor. The coefficient is positive and smooth on $s>0$, $\nu\in\mathbb R$. It equals $-\partial_s\Phi$ for the **limiting model** cumulative coefficient $\Phi$. The physical single-order result uses exact event inversion and separate relative tail estimates. On the reference band with $1\le s\le6$, $|\nu|\le1$ and $0<\kappa\le2.5767571091\times10^{-18}$, the explicit relative geometry bound is $84\kappa^{1/6}$. For the fixed equatorial cap of angular radius $0.4$, Stage 28 bounds the true source area relative to its own leading term by $82\kappa^{1/6}$ on the same domain. Its leading occupation is approximately $0.0391970170$. [Coefficient and quadrature](stage31/crossover_theory.md) · [Effective full-shell theorems](stage28/theory_draft.md)

- **Above critical.** The model has $C(s,\nu)\sim D_+(s)/\sqrt{\nu}$ with $D_+(s)>0$. Both physical descriptions give the same leading term in the joint overlap $1\ll\nu\ll\kappa^{-2/3}$. The ordinary-inclination one-order theorem has its own full-shell proof. [Positive matching](stage31/crossover_theory.md)
- **Below critical.** The model edge is $L=g^{-1}(-c_i\nu)$. The model coefficient decays as a positive $s$-dependent prefactor times $L^{11/4}\exp(-2sT_*\sqrt L)$, where $T_*$ is the limiting polar half-period. In the physical joint limit $L\to\infty$, $b^2L\to0$, with $s$ in a compact positive interval, the exact-edge formula is

  $$
  G_{\kappa,n}(i)\sim
  512S_*\sqrt{2\pi T_*}\,x_e^{11/4}n^{-1/2}e^{-n\gamma_e}.
  $$

  Here $x_e$ is the finite-spin spherical visibility edge and $\gamma_e$ is its half-period instability. The uncorrected critical coefficient matches in $1\ll-\nu\ll\kappa^{-4/9}$. A finite exponential correction first matters at $b^2L^{3/2}=O(1)$. At fixed $i\in[\pi/6,i_*)$, a separate theorem gives $\log G_{\kappa,n}/n\to-\Gamma_i$, where $\Gamma_i$ is the minimum extremal half-period instability over the visible spherical arc. [Moving-edge theorem](stage37/negative_matching.md) · [Fixed subcritical theorem](stage31/subcritical.md)

In the large-$s$ model, the enhancement peaks slightly below the critical angle, at $\nu\simeq-0.58624$, and its full width at half maximum is asymptotic to $3.04558/\sqrt s$ in $\nu$. This describes the model profile. Finite-spin comparisons with altered endpoint radii and width conventions were performed on compact folds. [Peak asymptotics](stage31/crossover_theory.md) · [Numerical comparisons](stage31/numerical_results.md)

## Conditional observables

- **Winding and time.** In the reference critical family, the conditional law of $(U,V)=(\kappa\Delta\phi/(2\pi),\,\kappa\Delta t/M)$ is supported in the limit on $V=4\pi U$. The leading value on each fold label is set by the radial trajectory. The cancellation in $\Delta t/M-2\Delta\phi$ leaves an order-$n$ contribution with coefficient $2.16217949143315\ldots$. The bounded remainder for that unscaled difference is established on compact fold cores. [Phase and time](stage32/phase_time.md)
- **Finite source selection.** Conditional emission positions approach a probability $p$ with uniform azimuth and polar density $d\theta/(T_*\sqrt{\Theta_0(\theta)})$ on the allowed traverse, where $\Theta_0(\theta)=3+\cos^2\theta-4\cot^2\theta$. The full-shell joint weak limit with $(U,V)$ is the product of $p$ and the limiting lapse law. A fixed region $D$ with $p(\partial D)=0$ and $p(D)>0$ contributes leading area $p(D)G_{\kappa,n}$ and preserves the renormalized leading time law. The theorem applies to fixed spatial weights and masks. [Source marginal](stage33/source_measure.md) · [Product limit](stage39/joint_observables.md)
- **Signed subcritical screen.** In the moving-edge regime, $n\gamma'_e(x-x_e)$ has a $\mathrm{Gamma}(1/2,1)$ limit. The two polar signs have equal leading weight. The signed square-root projection therefore gives $\beta/B_e\Rightarrow N(0,1/2)$ in the local vertical tangent-sky coordinate. The scale $B_e$ includes the finite observer projection and is of order $x_e^{1/4}n^{-1/2}$. This describes a geometric probability width. [Radial edge distribution](stage37/negative_matching.md) · [Screen projection and widths](stage39/joint_observables.md)
- **Subcritical timing contrast.** Subtract the ray’s time and azimuth from $n$ times the corresponding exact spherical half-period lapse at $x_e$, and multiply by $x_e^{3/2}$. Jointly with $Y=\beta/B_e$, their limits are $8+4Y^2$ and $4+2Y^2$. The constant terms come from the two radial legs. The time deficit has a shifted Gamma law. The lowest-order timing center needs correction on the same $b^2L^{3/2}=O(1)$ scale as inclination area matching. [Joint limit and center correction](stage40/edge_lapses.md)
- **Subcritical flash and source resolution.** A simultaneous fixed source patch of positive limiting occupation preserves the normalized Stage 40 screen and time law, including for a specified bounded bolometric weight. Inside one event bin, a full polar half-traverse shares the bin with $O(x_e^{-1})$ relative longitude windings. At a fixed radial label, consecutive returns to the same source longitude are separated by the limiting horizon rotation period for a fixed observer longitude. An interior latitude slice of width $O(x_e)$ samples a finite azimuth interval at that label. [Source law and resolved scales](stage41/flash_limit.md)
- **Whole-shell temporal coherence.** For an equatorial flash of latitude width $c x_e$, the radial shear of the phase based on $D=\Delta t/M-2\Delta\phi$ tends to zero on the concentration layer. The $m$th temporal harmonic tends to the normalized longitude Fourier coefficient times $\cos(mH_*/4)$. This preserves a normalized intra-order modulation for a localized longitude window. Azimuthally uniform emission has zero leading nonzero harmonics. [Coherence theorem and phase-shear mechanism](stage42/coherence.md)

## Finite-spin evidence and limitations

| Result | Evidence and scope |
| --- | --- |
| First area correction | In the reference critical and regular ordinary families, Stage 34 proves a first-order shift $s\mapsto s+bB_R$ in the leading coefficient. $B_R=0.93409438$ includes a contribution $1/T_*=0.82350255$ that survives at infinite radius and $0.11059183$ from the finite endpoints. The asymptotic remainder has no explicit practical-spin constant. Independent ray quadrature across 36 scenes compares the corrected, leading, and fixed-spin predictions. [Proof](stage34/first_correction.md) · [Numerical comparisons](stage34/results_summary.md) |
| Critical benchmark | At $\kappa=10^{-3}$, $n=20$, $\nu=0$, independent quadrature gives $1.60219513\times10^{-8}$ sr, with a separate certified geometry interval of relative radius $0.4594\%$. The direct cap estimate is about $3.85\%$. The mixed-precision cap classifier gives $[3.746353\%,4.031630\%]$, with relative half-width below $3.668\%$. The binary64 classifier still lacks a complete rounding-error proof. The 103 historical geometric enclosures have individually reported precision. [Independent replay](stage34/results_summary.md) · [Mixed-precision cap interval](stage44/results/cap_certificate.json) · [Case ledger](stage28/case_precision.md) |
| Source–time comparison | At $s=2,\nu=0$, the equatorial cap and unweighted time CDFs differ by up to $3.576$ and $0.844$ percentage points on the sampled thresholds at $n=20$ and $80$, respectively. These quadratures cover a declared compact fold domain and serve as diagnostics for the weak limit. [Numerical comparisons and resolution failures](stage39/numerical_results.md) |
| Moving subcritical certificate | At $b=1/1280$, $n=2560$ and $\tau=b^2L^{3/2}=0.45$, the full-shell area is in $[2.76625,2.76796]\times10^{-199}$ sr and contains the independent ray result. The ratio to the finite-edge formula is in $[1.006139,1.006761]$. At that spin and order, the ratio is in $[0.9830,1.0305]$ uniformly for $0.449\le\tau\le0.451$. The bound accounts for finite intercept, width inversion, edge integration and the far tail. [Proof](stage39/finite_error.md) · [Outward data](stage39/results/finite_certificate.json) |
| Subcritical time law | Six finite-spin scenes follow the approach to the screen–time parabola. In the $n=2560$, $\tau=0.45$ scene, about $27.15\%$ of the numerical mass still lies below the asymptotic deficit onset. Exact-ray cross-checks and finite linearization diagnose the error at that onset. [Finite timing results](stage40/numerical_results.md) |

## Carrying the results into the article

The literature comparison credits the critical viewing angle and NHEKline, spherical Kerr identities, and fixed-spin instability, azimuth and time parameters to prior work. Related equatorial crossovers use azimuthal order, and intrinsic photon-shell counting uses a phase-space measure. The article’s central claim is the exact polar-order **finite-observer solid-angle** law, with two physical inclination overlaps and conditional source and screen predictions in their stated domains. The archived literature comparison bounds the originality assessment to the papers and versions examined. [Literature matrix](stage29/literature_matrix.md) · [Originality assessment](stage29/novelty_statement.md)

The main argument can proceed from the radial scale and exact event bin to the two-sided crossover, then use the source–time product laws and subcritical screen–time contrast as consequences for observables. The first radial correction and representative ray and interval checks provide direct comparisons with the theory. The conditional incoming measure and redshift-weighted emission are distinct applications with their own assumptions. Detailed tail estimates and certificate arithmetic can support the main argument in appendices. [Conditional measures](stage35/README.md) · [Radiative example](stage36/README.md) · [Proof audit](stage38/proof_audit.md) · [Figure reproduction package](stage38/figure_package/README.md)

Stage 43 adds 22 finite-spin inclination scenes, extends the moving-edge comparison and two complex harmonics to $n=40960$, and proves relative turning-coefficient and slope control in the growing window. The reference strip tail at $n=2560$ is bounded using outward arithmetic. The timing and harmonic convergence runs are floating quadratures. The author-review package contains the 36 earlier area scenes, new inputs, numerical methods, and interval budgets. The flash theorem applies to the geometric arrival-time response of the specified source sphere. [Referee-revision results](stage43/results_summary.md) · [Reproduction and scope](stage43/reproduction.md)


Stage 44 independently certifies the full moving-edge area at $n=2560,10240,40960$ with $s=2$ and $\tau_{\rm edge}=0.45$. The pointwise area intervals have relative half-width below $0.094\%$. Each spin also has a certified interval for $G/G_{\rm fe}$ over $0.449\le\tau_{\rm edge}\le0.451$. For an equatorial annulus, the normalized flash harmonic gains a radial phase average weighted by $dR/\sqrt{\mathcal R_*}$, the radial source profile, and the transmission at prior disk crossings. The wide transparent annulus weakens the first harmonic, while partial occultation can increase its magnitude by shifting the surviving weight inward. [Finite certificates and disk response](stage44/results_summary.md)
