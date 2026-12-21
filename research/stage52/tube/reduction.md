# Continuous inclination windows for the physical-to-spherical CDF bound

## Result

Let $F_{n,t}$ denote the conditional time CDF of the unmasked exterior-return band of the [manuscript](../../../manuscript/main.tex), with both launch signs, a ZAMO at $R_o=30$, the source sphere at $R_s=10$, and exactly $n$ polar turns. Put $t=\tau_{\rm edge}$, $s=2$, $b=2/n$, $\kappa=b^3$, $L=(t/b^2)^{2/3}$ and $i=i_*-b^2(8L-4/L^2)/c_i$. For each $t$ use its own finite spherical visibility edge $X$, $\ell_e=1/(n\gamma'_e)$ and $z=(x-X)/\ell_e$. Here $x$ is the spherical fold label, distinct from the physical anchor $\xi$.

Let $F^{32}_{n,t}$ be the CDF under the **normalized** finite spherical law of the [Stage 49 reduction](../../stage49/tube/reduction.md#statement) on $0<z\le32$. This law uses the exact finite spherical coefficients and interval of nominal polar phase. It precedes any Taylor approximation in the radial label or truncation of the angular primitive.

**Proposition.** The following uniform bounds hold separately for each listed $n$,

$$
\sup_{0.449\le t\le0.451}\ \sup_{y\in\mathbb R}
\left|F_{n,t}(y)-F^{32}_{n,t}(y)\right| < 10^{-14}.
$$

The same bounds hold after any invertible affine transformation applied to both time variables, including the signed deficit $D_t$ or centered variable $Y$ with their finite coefficients. All threshold estimates hold in either direction and at both open and closed cuts.

| $n$ | $\kappa$ | Lower core area / $G_{\rm fe}$ | Upper near tail / $G_{\rm fe}$ | Upper far tail / $G_{\rm fe}$ | Uniform CDF error upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2560 | $4.76837158203125\times10^{-10}$ | 0.96653 | $6.849\times10^{-15}$ | $7.002\times10^{-191}$ | $7.086\times10^{-15}$ |
| 10240 | $7.450580596923828125\times10^{-12}$ | 0.96541 | $2.823\times10^{-15}$ | $2.970\times10^{-1073}$ | $2.924\times10^{-15}$ |
| 40960 | $1.16415321826934814453125\times10^{-13}$ | 0.96498 | $1.946\times10^{-15}$ | $6.541\times10^{-5036}$ | $2.017\times10^{-15}$ |

The rows cover all intermediate inclinations within their specified $t$ windows. Spin remains discrete. Each table entry is rounded outward separately from the full-precision [interval budgets](results.json). The error term is additive to any bound for the subsequent approximation of $F^{32}_{n,t}$.

## 1. Covering the moving edge without point sampling

Each order uses one interval for the entire parameter window. The map $t\mapsto L$ is strictly increasing, $c_i>0$ and $8+8/L^3>0$. Therefore $i$ is strictly decreasing. Evaluate the two endpoint inclinations and propagate their closed interval into every angular and sky calculation. On the edge brackets, the spherical visibility potential has positive inclination derivative

$$
\partial_i\Theta_i(x,0)=-a^2\sin(2i)+2\ell_c(x)^2\cot i\,\csc^2 i>12.9 .
$$

The near-chart checks below give $\Theta_x>7$. Hence the root $X(t)$ is unique and increasing, and the interval joining the two bisection brackets covers the continuum of roots. The derivative and both brackets are recorded per order. In particular the roots are confined to the following rounded ranges.

| $n$ | $X$ lower | $X$ upper | Physical anchor floor |
| ---: | ---: | ---: | ---: |
| 2560 | 0.00497643 | 0.00499122 | 0.004 |
| 10240 | 0.00197427 | 0.00198014 | 0.0016 |
| 40960 | 0.00078339 | 0.00078572 | 0.00065 |

All terms evaluated at the edge, including $\gamma'_e$ in $\ell_e$, use this root cover. Its width accounts for the actual parameter variation. The complete core $X+\ell_e[0,32]$ lies above its physical floor and below $0.09$, allowing a drift of $2\times10^{-74}$ on either side.

## 2. Rechecking the narrow-width reduction throughout the window

The [program](window_tube.py) reruns the [Stage 44 near guards](../../stage44/edge_certificate.py) with the full inclination interval. They exclude all smaller anchors by the visibility upper bound. From the floor through $0.1$ they also certify the bounds on $\Theta_x,\Theta_w$, the polar factors and their derivatives, the two-leg intercept, $\gamma>0.06$ and $\gamma'>0$. In addition, the [Stage 49 direct quartic comparison](../../stage49/tube/reduction.md#independent-check-of-the-two-geometric-inputs) is replayed for the full width band $0<w\le0.01$. This second route does not require a previously estimated small width. The signs of its radial quotient coefficients are independent of inclination, while the conversion to actual sky area uses the new angular interval.

Specifically, on 512 geometric anchor cells from each floor to $0.1$, the direct comparison proves $w/\xi^2<10^{-150}$ for all physical events. The same comparison on 512 more cells from $0.09$ to $3$ gives a necessary upper width $W_f$ for the far region. The sky Jacobian and impact area checks give $\Omega_{\rm far}\le\sqrt{W_f}$, including both signs. These charges can overlap the near bound.

All derivatives in the [Stage 49 endpoint proof](../../stage49/tube/reduction.md#radial-residual-and-physical-time) are enclosed again with the new input intervals. In particular the sky factor is differentiated at fixed observer potential, so the singular fold factor cancels. The radial secant is regular at the anchor. The code encloses its spherical integrand and derivative on 64 anchor intervals times 39 radial subintervals. There is no transfer of a sampled constant from the central inclination. The same argument and the new bounds give

$$
|\xi-x|\le2w,\qquad
|u_{\rm phys}-u|<10^{-43},\qquad
|\mathsf t_{\rm phys}-\mathsf t_{\rm sph}|<10^{-28}.
$$

Here $u=\log(\mathcal A(x)/w)/\gamma(x)-n+\sigma d(x)$ is the nominal coordinate for the true width. The absolute Jacobian $\gamma(x)w$ of this change is exact. A physical threshold can change its decision only in a phase interval of length at most $2\times10^{-28}$ on the common part of the two bins, since the nominal time derivative in $u$ exceeds one. Two endpoint strips of total length at most $4\times10^{-43}$ cover any bin disagreement. The sign-specific nominal density and the physical density are below three times the nominal unit-bin average on these strips. The smooth relative error on the common part is below $10^{-68}$. Integrating over the core and dividing by the total mass gives the uniform core CDF error

$$
E_{\rm core}\le \frac{2\alpha}{1-\alpha}<10^{-25},
\qquad \alpha=3(4\times10^{-43}+2\times10^{-28})+10^{-68}.
$$

This part of the proof transfers the time distribution before any asymptotic expansion. The tail below dominates the result.

## 3. Integrating correlated exponents and the positive tail

Define $E(z)=n[\gamma(X+\ell_e z)-\gamma(X)]$. Enclosing these two values independently can introduce errors of order one in $E$ at small $z$. We retain the shared edge using

$$
E(0)=0,\qquad
E(b_1)-E(a_1)=
\int_{a_1}^{b_1}\frac{\gamma'(X+\ell_e v)}{\gamma'(X)}\,\mathrm dv .
$$

On every radial cell, enclose the integrand over the whole cell and multiply by its positive length. The running sum encloses $E$ at each successive endpoint for every admissible $t$. Both numerator and denominator are strictly positive. Thus the upper endpoint value of $E$ gives the lower weight on a cell and the lower endpoint gives the upper weight. Keeping each full interval in the running sum allows for all variations in $X,\ell_e,\gamma'$ without assuming they are independent random variables.

Factor $G_{\rm fe}=N_e e^{-n\gamma_e}$ with

$$
N_e=2(S_oB_o)_e\mathcal A_e\sinh(\gamma_e)
       \sqrt{\pi\ell_e/\Theta'_e}.
$$

For a cell of $z$ the regular factors of the integrand relative to $G_{\rm fe}$ are

$$
\frac{\sqrt{\ell_e}\,\mathcal A(x)}{N_e\sqrt{\Theta_{\rm sec}}}
\frac{(S_oB_o)(\xi,w)\Theta_x(x,0)}{\Theta_x(\xi,w)}
(1-e^{-\gamma(x)})\,e^{-E(z)}.
$$

Here $\Theta_{\rm sec}=\Theta_i(x,0)/(x-X)$ is evaluated by the regular divided difference of the spherical impacts. All factors except the exponential are enclosed directly on the cell. Multiply by the sum of the sign factors $e^{\gamma d}+e^{\gamma(1-d)}$, bounded below by $2e^{\gamma/2}$ and above by $1+e^\gamma$. Multipliers $0.999$ and $1.001$ respectively cover the finite-width bin endpoints by Section 2. The remaining integral of $z^{-1/2}$ is exactly $2(\sqrt{b_1}-\sqrt{a_1})$.

- The core lower mass uses 1024 equal intervals on $[0,32]$. This is a larger certified lower region than the one used for the earlier single-parameter estimate.
- The near tail starts at $32$ and extends to a common terminal label chosen from the lower bounds on $X$ and $\ell_e$. The check verifies $0.09000099<X+\ell_e z_{\rm end}<0.09999$ for every parameter. This covers all physical anchors through $0.09$ even with the fold drift. Geometric steps have ratio approximately 1.002 until $z=64$, then 1.01. Each actual dyadic right endpoint is used as the next left endpoint. The last interval is clipped at $z_{\rm end}$.
- The far charge in units of $G_{\rm fe}$ is $\sqrt{W_f}\exp(n\sup\gamma_e)/\inf N_e$. This is the only step needing the exponentially small absolute edge scale. It remains below $10^{-180}$.

Write $C_{\min},T_{\rm near},T_{\rm far}$ for these three positive bounds. For a probability conditioned on the physical core, dropping the complement can change the CDF by at most the omitted probability. This gives the stated error estimate

$$
\sup_y|F_{n,t}(y)-F^{32}_{n,t}(y)|
\le E_{\rm core}+\frac{T_{\rm near}+T_{\rm far}}{C_{\min}} .
$$

## Replay

Use the [pinned packages](../../../reproducibility/requirements.txt) from the repository root. The first command recomputes all checks and rewrites the result. The second recomputes and compares with the archived numbers without writing.

~~~sh
python3.12 -B research/stage52/tube/window_tube.py
python3.12 -B research/stage52/tube/window_tube.py --check
~~~

The arithmetic uses 264-bit Arb with assertions enabled. The reuse of the [Stage 49 code](../../stage49/tube/certify.py) concerns the formulas, bounds and chart checks. Every inclination-dependent input is supplied anew as an interval. The numerical statements rely on the arithmetic implementation and the cited analytic estimates.
