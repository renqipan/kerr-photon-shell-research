# Weak source selection on one exact polar order

Use the physical shell, observer fold and parameters of [Stage 32](../stage32/phase_time.md), with source radius $10M$ and observer radius $30M$. The source weight is a fixed spatial function of the first returning point on that source sphere. Solid angle is measured on the observer's local screen. Write $A_n[f]$ for its weighted area and $G_n=A_n[1]$. The limiting polar potential is $\Theta_0(\theta)=3+\cos^2\theta-4\cot^2\theta$, with turns $\theta_-$ and $\theta_+=\pi-\theta_-$. Let $\bar f(\theta)$ be the uniform azimuth average of $f$. Then for every fixed continuous $f$ on the source sphere,

$$
\sup_{\substack{|\nu|\le1, n\in\mathbb N\\1\le nb\le6}}
\left|\frac{A_n[f]}{G_n}-p[f]\right|\longrightarrow0,\qquad
p[f]=\frac{1}{T_*}\int_{\theta_-}^{\theta_+}
\frac{\bar f(\theta)}{\sqrt{\Theta_0(\theta)}}\,d\theta,\qquad
T_*=\int_{\theta_-}^{\theta_+}\frac{d\theta}{\sqrt{\Theta_0(\theta)}} .
$$

The statement holds on every compact subdomain of the displayed physical family. The normalization is $p[1]=1$. This is weak convergence of the pushforward of the conditional solid angle.

## The complete phase, signs, and parity

On a fixed fold interval of [Stage 23](../stage23/closure_proof.md#2-full-phase-existence-exactly-one-near-root-per-sign), there is one near root per sign and in every full event phase $\eta\in[0,1]$. The terminal polar phase in half-period units is $n+j_\sigma-1/2+\eta$, with $j_-=0$ and $j_+=1$ off the fold. The physical initial observer phase is already included in the exact root equation. Its one-sided closures at the fold take the limits of the two sign branches. The fold itself has zero solid angle. Neither phase endpoints nor parity need to be randomized.

With $V_*=2\sqrt3-3$, $m_*=-V_*/(3+2\sqrt3)$ and $K_*=K(m_*)$, the limiting signed latitude on each branch is

$$
z_{*,\sigma,n}(\eta)=(-1)^{n+j_\sigma}\sqrt{V_*}\,
\operatorname{sn}\!\left(2K_*(\eta-\tfrac12)\mid m_*\right).
$$

It runs from one turn to the other, in opposite directions on the two branches. The actual form has the same expression with the actual impacts. By smoothness at those impacts the distance in latitude between the actual and limiting paths is $O_K(b^2)$, uniformly over $\eta$, the signs and parity on a fixed core $K$. In the substitution $z=\sqrt{V_*}\sin\chi$, the Mino-time density is $d\chi/\sqrt{W_*+V_*\sin^2\chi}$ with $W_*=3+2\sqrt3$. It is regular at each turn. Equivalently the simple zeros of $\Theta_0$ give integrable inverse square-root edges in $\theta$. The phase measure $d\eta$ on either complete branch pushes to $\Theta_0^{-1/2}\,d\theta/T_*$, including for sources asymmetric under equatorial reflection.

## Deterministic azimuth averaging

On each fixed core the included branch satisfies $\rho_{\kappa,\sigma}/b^6=a_0(Z,s,\nu)+O_K(b)$, with the leading density independent of $\eta$. The exact unwrapped source angle $\Phi$ satisfies $\Phi_\eta\ge c_K b^{-2}$ and $b^2\Phi_{\eta\eta}=O_K(b)$ by the [Stage 24 positive-speed calculation](../stage24/source_limit.md#2-the-fast-azimuth-on-a-compact-order-core). If the orientation convention gives the negative of this azimuth, use the corresponding sign in the inverse-speed calculation. Any additive launch azimuth cancels in the estimates.

For a Lipschitz weight on the sphere, freeze the latitude profile at $z_{*,\sigma,n}(\eta)$. The error in replacing the true weight is $O_K(b^2)\operatorname{Lip}(f)$. At frozen latitude, the zero-mean azimuth fluctuation has a $2\pi$-periodic primitive $U(\eta,\phi)$ in $\phi$. Subtracting its azimuth mean can make the primitive zero-mean as well. Both $U$ and its a.e. partial derivative in $\eta$ are bounded by a constant times $\|f\|_\infty+\operatorname{Lip}(f)$: the frozen polar phase is uniformly Lipschitz, and the limiting track stays away from the poles. Integrating

$$
f(\theta_*(\eta),\Phi)-\bar f(\theta_*(\eta))
=\frac{dU(\eta,\Phi)/d\eta-\partial_\eta U(\eta,\Phi)}{\Phi_\eta}
$$

over $\eta$ gives an $O_K(b^2)$ error in this same norm. The boundary term and the integral of $\partial_\eta U$ have a factor $O_K(b^2)$ from inverse speed. The derivative of the inverse speed is $O_K(b^3)$. The identity and bound follow first for smooth approximations and then by uniform convergence with bounded Lipschitz constants. Replacing $\rho_{\kappa,\sigma}/b^6$ by $a_0$ before this step costs $O_K(b)\|f\|_\infty$. The resulting core integral has the same polar probability $p$ for every $Z$, every sign and both parities.

For the full shell, the positive physical and model complement masses are bounded by the [Stage 23–24 geometric tails](../stage24/threshold_proof.md), and $G_n/b^6$ is uniformly bounded below at small $b$. Let $\tau_K$ bound the sum of the two normalized complement charges in the limit superior. Then $\tau_K\to0$ as the core grows. For sufficiently small $b$ with $K$ fixed, this gives a bound of the form

$$
\left|A_n[f]/G_n-p[f]\right|
\le C_K b\bigl(\|f\|_\infty+\operatorname{Lip}(f)\bigr)
+ C\|f\|_\infty\bigl(\tau_K+o_K(1)\bigr).
$$

Here Lipschitz distance is the geodesic distance on the unit source sphere, and $o_K(1)$ includes the fixed-far remainder. First let $b$ decrease and then enlarge $K$. This gives convergence also uniformly over the bounded-Lipschitz unit ball. It gives no full-shell power rate for that class without control of the constants on growing cores. Uniform approximation by Lipschitz functions then proves the result for a fixed continuous weight. In particular there is no claim of uniform convergence over the unit ball of all bounded measurable weights.

For a fixed Borel region $D$ with $p(\partial D)=0$, Lipschitz distance cutoffs from above and below bound $\mathbf1_D$. Their $p$ gap tends to zero with the measure of the boundary collar. This yields uniform convergence in the same physical parameters for each such fixed region. It includes the caps and latitude bands below. A circular cap boundary and a latitude circle have zero $p$ measure, because $p$ has a density in azimuth and latitude on the interior and zero mass at the turns. The distance-cutoff proof does not control a source whose footprint contracts or changes with $b$, nor does it convert geometric area into flux or propagation through a medium.

## Independent finite calculations and interval scope

The numerical replay computes limiting occupations with the regular $\chi$ variable. At finite spin it separately solves the two exact event-bin width boundaries on the near fold at each $Z$. It integrates the positive solid angle in width directly between those boundaries. The indicator uses the actual terminal $z$ and the full, unreduced azimuth in the cap dot product. For latitude $\lambda_c$, azimuth $\phi_c$ and radius $c$, the test is $z\sin\lambda_c+\sqrt{1-z^2}\cos\lambda_c\cos(\Phi-\phi_c)>\cos c$. Both polar signs are included. The benchmark uses $\kappa=10^{-3}$, $n=20$, $\nu=0$ and the zero-azimuth equatorial cap with $c=0.4$. [Replay](reproduce.py) · [Raw quadrature and certificate](results/occupations.json)

The recorded numerical refinements change the radial, label and width quadrature orders and expand the compact fold. Their estimates probe the genuinely oscillatory indicator. Their difference is a numerical diagnostic and does not bound the unsampled indicator crossings or the physical complement. For the full-shell interval we replayed the Stage 28 Arb atlas and composition. Its direct accepted strips use inside, outside and unresolved boxes for the original cap condition. Outside those strips the certified azimuth-average contribution is accompanied by a proven finite discrepancy bound and a positive geometric complement charge. For the benchmark the resulting full-shell fraction is

$$
0.02789957161754 \le A_n[\mathbf1_{\mathrm{cap}}]/G_n \le 0.05000990016927 .
$$

The half-width divided by the midpoint is $28.38\%$, so the $10\%$ enclosure target remains open. Narrower direct quadrature differences do not remove the interval uncertainty in the remaining main azimuth-average plus discrepancy blocks. In the prior independent budget the main average interval alone spans about $1.56\times10^{-10}$ sr, and the main bounded-variation discrepancy upper is about $9.94\times10^{-11}$ sr. By contrast the certified complement cap discrepancy is below $2.27\times10^{-17}$ sr. The bottleneck is the main interval quadrature, including its oscillatory phase and density bounds. [Full-shell certificate](../stage28/results/source.json) · [Budget and strip coverage](../stage28/results_summary.md#wider-finite-strips)

| Fixed source weight | Limit $p[f]$ | Direct finite, $\kappa=10^{-3}$, $n=20$ | Direct finite, $\kappa=1.25\times10^{-4}$, $n=40$ |
|---|---:|---:|---:|
| Constant | 1 | 1 | 1 |
| Equatorial cap, radius $0.4$ | 0.0391970 | 0.038662 | 0.038970 |
| Cap at latitude $0.35$, azimuth $0.6$, radius $0.28$ | 0.0223189 | 0.021890 | 0.022240 |
| Cap at latitude $0.60$, azimuth $-1.0$, radius $0.22$ | 0.0226648 | 0.022231 | 0.022425 |
| Equatorial band, half-width $0.10$ | 0.0952500 | 0.094128 | 0.094921 |
| Equatorial band, half-width $0.20$ | 0.1915033 | 0.189163 | 0.190449 |
| $z$ | 0 | $-0.008459$ | $-0.002208$ |
| $P_2(z)=(3z^2-1)/2$ | $-0.154940$ | $-0.149058$ | $-0.153487$ |
| $z\sqrt{1-z^2}\cos\phi$ | 0 | $-0.000146$ | $-0.000025$ |

All angular arguments are in radians. The azimuth mean vanishes for the last weight and the polar symmetry makes $p[z]=0$. The finite table uses the largest quadratures at each spin, with model label cutoffs 14 and 12, respectively. For the benchmark cap the final two quadratures report $0.038624$ and $0.038662$, with $0.040078$ on the coarsest run. The final two used different label cutoffs. The highest resolution resolves the finite equatorial cap numerically near the center of its certified interval, while the other examples are compact-core diagnostics.
