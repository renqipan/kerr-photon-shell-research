# Time-deficit onset from independent phase boundaries

## Findings

The numerical test uses the two radial legs and sky geometry in the [paper](../../../manuscript/main.tex). It measures the geometric order, including both signs, with neither a source mask nor an emission law. The threshold convention follows the [finite-bin analysis](../finite_bin_theory.md). Write $Y=(D_t-I_e)/B_t$, $A=X^{3/2}\tau_e/B_t$, $X=x_e$ and $F_n(y)=\Pr(Y\leq y)$. The two onset probabilities are $P_e=F_n(0)$ and $P_8=F_n((8-I_e)/B_t)$.

The [boundary results](boundary.json) cover five pairs $(s,\tau_{\rm edge})$, namely $(1,0.2)$, $(1.5,0.3)$, $(2,0.45)$, $(3,0.65)$ and $(4,0.8)$. Their products are distinct. Each pair has seven orders from 2560 through 2,684,354,560. The reference pair also has $n=640$. No coefficient was estimated from the CDFs. For the reference pair,

| $n$ | $P_e$ | $P_e/P_{e,0}$ | $P_8$ | $P_8/P_{8,0}$ | $(8-I_e)/(B_t A)$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 640 | 0.11448365 | 0.825211 | 0.34322900 | 0.912921 | 0.957630 |
| 2560 | 0.09760938 | 0.886455 | 0.27409407 | 0.922692 | 0.922659 |
| 10240 | 0.08101916 | 0.927035 | 0.2217524 | 0.942210 | 0.916142 |
| 40960 | 0.06613679 | 0.953443 | 0.17918690 | 0.959926 | 0.918461 |
| 655360 | 0.04287973 | 0.981274 | 0.1154990 | 0.982580 | 0.926115 |
| 10485760 | 0.02732234 | 0.992528 | 0.07351539 | 0.992845 | 0.930647 |
| 167772160 | 0.01729004 | 0.997028 | 0.04651085 | 0.997123 | 0.932682 |
| 2684354560 | 0.01091161 | 0.998820 | 0.02935077 | 0.998852 | 0.933527 |

The two leading predictions used here are

$$
P_{e,0}=\frac{2}{3}\sqrt{\frac{T_*}{\pi}}\left(\frac{s\tau_{\rm edge}}{n}\right)^{1/6},
\qquad P_{8,0}=\sqrt A\,\Phi(B_R),\qquad B_R=0.9340943830\ldots .
$$

Across the five paths, the last two orders give effective exponents $-\log(P(16n)/P(n))/\log 16$ between $0.16567$ and $0.16628$ for $P_e$, and between $0.16571$ and $0.16629$ for $P_8$. At the highest order, $(P_e/P_{e,0}-1)/A$ is between $-1.39945$ and $-1.39879$, approaching the predicted $-7/5$. The two different coefficients matter even at very large order.

### Profile and correction tests

We evaluate $v=Y/A$ at $-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1,1.5,2$. The first error column is the maximum of $|F_n(Av)/\sqrt A-\Phi(v)|$. Other columns are absolute CDF discrepancies. “Tilt” integrates $G$ against the exponentially weighted bin, and “radial” integrates $G+\delta C$ with $\delta=\ell_e/X$ as in [Theorem 1](../finite_bin_theory.md). Fixed thresholds are $Y=0.5,1,2$. Maxima span all five paths at the indicated order.

| $n$ | Scaled profile | Tilt, moving | Radial, moving | Tilt, fixed | Radial, fixed |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2560 | 0.16034 | $2.57\times10^{-4}$ | $6.69\times10^{-5}$ | $1.41\times10^{-3}$ | $3.96\times10^{-5}$ |
| 40960 | 0.06783 | $2.02\times10^{-5}$ | $4.52\times10^{-6}$ | $2.16\times10^{-4}$ | $9.70\times10^{-7}$ |
| 2684354560 | 0.00176 | $1.63\times10^{-9}$ | $1.25\times10^{-10}$ | $1.32\times10^{-7}$ | $7.81\times10^{-13}$ |

The last fixed-threshold discrepancy approaches the numerical sensitivity of the calculation. The tests concern sampled thresholds. The uniform claim rests on the analytical argument. The angular correction is tested separately by [the model comparison](../scan_cdf.py).

## Phase-boundary algorithm

[boundary.py](boundary.py) imports no earlier project solver. Its reference calculation retains finite spherical functions and uses the deep-edge logarithmic approximation only in the exponentially narrow impact variable. It does not use the Gamma density, the onset profile, the polynomial radial correction or sampled time indicators to obtain reference values.

1. Solve the finite-spin visibility equation at 60 decimal digits. Use Carlson symmetric integrals and complex-step spherical derivatives at fixed spin. Write $x=X+\ell_e At^2$ with $t\ge0$. The potential is evaluated via its exact difference quotient from the fold. The measure uses Eqs. (9)–(11) at $w=0$. Factor the $t$ from $\sqrt{\Theta_i}$ against the label Jacobian. Evaluate $n[\tau(x)-\tau_e]$ and $n[\gamma(x)-\gamma_e]$ by Gaussian integration of their derivatives. This avoids subtraction of large absolute lapses.
2. At each $x$ compute $J(x)=x^{-3/2}I(x)$ from Eq. (39), subtracting the radial kernel algebraically before quadrature. For $x-X<10^{-6}X$ use the first derivative to difference $J$ from its edge value. Compute the log-width constant separately from the regular part of the radial clock. In terms of $y=(R-r_c)\exp(-p)$ the expression is

$$
\log\mathcal A(x)=
\sum_{R=10,30}\left[\log\frac{2(R-r_c)}{d_c}
 +\int_0^\infty\left(\frac{\lambda_r}{\sqrt{\lambda_r^2+4r_c y+y^2}}-1\right)\mathrm dp\right].
$$

3. For the polar motion use the northern turn as phase zero. Put $H=q+\ell^2-a^2$, $D=\sqrt{H^2+4a^2q}$, $W=(H+D)/2$, $V=q/W$, $m=a^2V/D$, and let $K,E$ denote the complete integrals at $m$. Then $\cos\theta=\sqrt V\operatorname{cn}(2Kp\mid m)$. The mean-free primitive is $P_x(p)=\sqrt D[E(\operatorname{am}(2Kp)\mid m)-2Ep]$ with period one. At a launch offset $\sigma d$, $j_-=0$, $j_+=1$, and $u=j_\sigma-1+\eta-\sigma d$, solve

$$
v=\frac{n[\tau_e-\tau(x)]+J(x)-J(X)-u\tau(x)-P_x(\eta)+P_x(\sigma d)}{\tau_e}.
$$

The right side decreases with $\eta$ since its derivative is minus the instantaneous spherical time rate times $T/\tau_e$. If $\eta_0$ is the clipped lower boundary, the integrated width is

$$
\mathcal A(x)e^{-\gamma(x)(n+j_\sigma-\sigma d)}
\operatorname{expm1}\big(\gamma(x)(1-\eta_0)\big).
$$

4. Split the label integral at crossings of the two end phases with each time threshold. The small launch displacement produces a narrow second-sign contribution even at zero. At $n=2560$ it is approximately $3.60\times10^{-12}$ in joint probability. The code rejects thresholds just inside the unresolved negative-sign tangency window. No such threshold occurs on the stated grids. Evaluate both signs separately and normalize by their combined full-bin mass. Remove the common exponential factor before summation.
5. The coarse and fine rules use 12 and 24 nodes per label panel up to $z_e=36$ and $64$, 18 and 32 nodes per radial panel up to $p=41$ and $48$, and 8 and 12 nodes for the derivative integrals. The largest observed change in joint probability by sign is below $1.8\times10^{-13}$. The largest log width scale at the inner edge is below $-178$.

## Further independent checks

- [direct.py](direct.py) replaces the logarithmic radial inversion by numerical solution of the finite-width quartic clock and time boundaries. It uses $r-r_c=\rho\cosh H$ where $\rho=r_t-r_c$, evaluates the root quotient after scaling $\rho$ by $\sqrt w$, and keeps the upper limit in logarithmic form. The lapse and bin widths are recomputed. The angular data, spherical sky factor and label subdivision are shared. Corrections to these shared factors proportional to $w$ are neglected. Below binary64 range explicit powers of $w$ vanish, while $\log w$ still sets the radial lapse. For $s=2$, $\tau_{\rm edge}=0.45$, orders 640, 2560 and 40960, the seven thresholds per order are $v=-0.5,0,0.5,1,2$, $D_t=8$ and $Y=0.5$. The largest sign-resolved difference from the logarithmic calculation is $6.35\times10^{-13}$ or less. Changing the direct label and radial rules from $(12,24)$ to $(24,40)$ changes these probabilities by less than $6.25\times10^{-13}$. [Direct data](direct.json)
- [quartic.py](quartic.py) checks twelve individual boundary rays at 40 and 65 decimal digits. It retains nonzero impact offsets, integrates the quartic directly, uses an equator-based negative elliptic parameter, reevaluates the spherical center, and checks the integer order. The maximum absolute residuals of the phase and scaled time $Y/A$ are both below $4.90\times10^{-12}$ for the binary64 width inputs. At $n=640$, $t=0.6$, two additional 105-digit runs resolve $|\lambda_r\Lambda-\log(\mathcal A/w)|$ near $5.49\times10^{-73}$ and $4.19\times10^{-73}$ on the two signs. Zero residuals printed at lower precision merely indicate unresolved differences. [Ray data](quartic.json)
- Against the four [archived Stage 43 fine runs](../../stage43/results/timing.json), the largest differences are below $9.5\times10^{-5}$ in $P_e$, $3.91\times10^{-4}$ in $P_8$, and $7.8\times10^{-10}$ in log area. The archived CDFs count indicators over sampled widths. They serve as an external numerical comparison within the project.

These are floating-point consistency checks. They supply neither directed interval enclosures nor a finite-spin bound on neglected tails. The highest-order results rely on the logarithmic radial reduction. Direct inversions cover only the three listed orders.

## Replay

Use Python 3.12 and the [pinned dependencies](../../../reproducibility/requirements.txt). From the project root, run

~~~sh
python3.12 -B research/stage46/validation/boundary.py --output research/stage46/validation/boundary.json
python3.12 -B research/stage46/validation/direct.py --output research/stage46/validation/direct.json
python3.12 -B research/stage46/validation/quartic.py --output research/stage46/validation/quartic.json
~~~

Each program also prints its results to standard output when the output option is omitted. The three JSON files record raw probabilities and checks with additional digits for replay.
