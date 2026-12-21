# Time-law reduction on continuous spin and inclination rectangles

## Scope and result

Fix the order $n$ in the table. Put $t=\tau_{\rm edge}$, $b=s/n$, $\kappa=b^3$ and $a=\sqrt{1-\kappa^2}$. Allow both coordinates to vary independently in the closed rectangle

$$
\mathcal B=[1.99,2.01]\times[0.449,0.451].
$$

Use $i=i_*-[8(bt)^{2/3}-4b^6/(bt)^{4/3}]/c_i$. For every $(s,t)\in\mathcal B$ let $F_{n,s,t}$ be the normalized arrival-time CDF of the full unmasked exterior-return band at $R_o=30$, $R_s=10$, including both polar signs. Let $F^{32}_{n,s,t}$ denote the [finite spherical law](../../stage49/tube/reduction.md#statement), normalized over $0<z\le32$ with its own exact edge $X$ and $\ell_e=1/(n\gamma'(X))$. All affine changes of time, including the centering and scaling of the deficit, are applied identically to the two laws for each scene.

**Proposition.** For each listed $n$ the following absolute CDF estimate holds uniformly in both parameters and in the time threshold,

$$
\sup_{(s,t)\in\mathcal B}\sup_{y\in\mathbb R}
\left|F_{n,s,t}(y)-F^{32}_{n,s,t}(y)\right|<10^{-14}.
$$

| $n$ | $X$ enclosure | Core lower / $G_{\rm fe}$ | Near tail upper / $G_{\rm fe}$ | Far tail upper / $G_{\rm fe}$ | CDF error upper |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2560 | $[0.00495982,0.00500785]$ | 0.93282 | $6.251\times10^{-15}$ | $1.497\times10^{-190}$ | $6.702\times10^{-15}$ |
| 10240 | $[0.00196768,0.00198674]$ | 0.93231 | $2.547\times10^{-15}$ | $1.927\times10^{-1072}$ | $2.732\times10^{-15}$ |
| 40960 | $[0.00078078,0.00078834]$ | 0.93216 | $1.748\times10^{-15}$ | $6.966\times10^{-5034}$ | $1.876\times10^{-15}$ |

All entries round the [stored enclosures](box.json) outward independently. The spin is continuous within each order, with $\kappa\in[(1.99/n)^3,(2.01/n)^3]$. The result leaves gaps between the three spin ranges. It supplies an additive error before approximating the spherical density or time.

## Covering the two parameters

Each order uses **one closed box** for the parameter rectangle. Set $U=(bt)^{2/3}$ and $A=8U-4b^6/U^2$. Then

$$
b\,\partial_b A=\frac{16}{3}U\left(1-\frac{7b^4}{2t^2}\right)>0,\qquad
t\,\partial_t A=\frac{16}{3}U\left(1+\frac{b^4}{t^2}\right)>0.
$$

Thus $i$ decreases in both coordinates. Compute its extrema at the two diagonal corners and propagate the whole interval into the observer and visibility formulas. The checks give $\partial_i\Theta_i(x,0)>12.9$ and $\partial_x\Theta_i(x,0)>7$ on the initial edge brackets at every admissible spin and angle. The root decreases in $i$ at fixed spin. We retain the entire spin interval even when solving for the edge at an extreme inclination. This avoids a monotonicity assumption about how the root changes with $\kappa$.

The initial brackets are $[0.004,0.006]$, $[0.0016,0.0025]$ and $[0.00065,0.001]$. For each extreme inclination the potential has opposite strict signs at the two ends for all spins. With $B$ the current bracket and $m$ its midpoint, intersect it six times with the Newton enclosure

$$
B_{\rm new}=B\cap\left(m-\frac{\Theta_i(m,0)}
                                   {\partial_x\Theta_i(B,0)}\right).
$$

The mean value theorem at each fixed spin gives inclusion at every step. The interval joining the two resulting root enclosures therefore contains every actual $X$. Every subsequent calculation uses this interval or an interval containing it.

## Narrow widths, time shifts and tail charges

The [box program](box_tube.py) reruns the [inclination-window proof](reduction.md) with interval $b,\kappa,a,i$. The floors exclude all smaller anchors by visibility. The [direct radial comparison](../../stage49/tube/reduction.md#independent-check-of-the-two-geometric-inputs) covers $0<w\le0.01$ and proves $w/\xi^2<10^{-150}$ for near events. It also bounds the far area at $\xi\ge0.09$ by the square root of the necessary width. Both checks run over the complete rectangular spin and angle enclosures, including the conversion to sky area.

The finite derivatives, fold and phase inequalities are verified again at each order over the same intervals. In particular $\gamma>0.06$, $\gamma'>0$ on the near strip and the nominal time derivative in phase exceeds one. The physical anchor displacement is at most $2w$, the phase error is below $10^{-43}$, and the unscaled time error is below $10^{-28}$. The [endpoint argument](../../stage49/tube/reduction.md#from-interval-endpoints-to-a-uniform-cdf-bound) gives the normalized core discrepancy $E_{\rm core}<10^{-25}$ for either direction of a threshold, with or without the boundary.

We improve the interval estimate of the derivative ratio in the tail calculation. Let $T(x)$ be the spherical polar half-period and let $\zeta=\kappa^2/x^3$. Differentiating $\gamma(x)=2\sqrt{x(1+x)(1+\zeta)}\,T(x)$ gives

$$
\gamma'(x)=\sqrt{\frac{1+x}{x}}\,H(x),\qquad
H(x)=\frac{[1-2\zeta+x(1+\zeta)/(1+x)]T(x)+2x(1+\zeta)T'(x)}
              {\sqrt{1+\zeta}}.
$$

For $x=X+\Delta$ with $\Delta=\ell_e z$, evaluate

$$
\frac{\gamma'(x)}{\gamma'(X)}
=\sqrt{\frac{1+\Delta/(1+X)}{1+\Delta/X}}\ \frac{H(x)}{H(X)}.
$$

This form preserves the shared dependence on $X$ in the rapidly varying radical. On each cell intersect the resulting enclosure for the increment of $E(z)=n[\gamma(X+\ell_e z)-\gamma(X)]$ with the direct derivative-ratio bound. Both include the entire increment by integration over the cell. This extra intersection explains why the upper errors can be smaller than those reported for the narrower $s=2$ calculation.

The [positive integration rule](reduction.md#3-integrating-correlated-exponents-and-the-positive-tail) then gives the lower core mass $C_{\min}$, upper near charge $T_{\rm near}$ and upper far charge $T_{\rm far}$, each in units of the scene's own $G_{\rm fe}$. It uses 1024 cells up to $z=32$, followed by 757, 946 or 1133 positive tail cells respectively, extending beyond all anchors with $\xi\le0.09$. Finally the conditional CDF changes by at most

$$
E_{\rm core}+\frac{T_{\rm near}+T_{\rm far}}{C_{\min}}.
$$

## Replay

Run from the repository root with [pinned packages](../../../reproducibility/requirements.txt) and assertions enabled. The first command recomputes and writes the interval budget. The second compares a fresh run against the saved numbers.

~~~sh
python3.12 -B research/stage52/tube/box_tube.py
python3.12 -B research/stage52/tube/box_tube.py --check
~~~

The calculation uses 264-bit Arb arithmetic. The function `box_edge(n)` in the same program initializes the shared spin and observer intervals and returns the moving edge enclosure for subsequent estimates. The [single-spin calculation](window_tube.py) remains reproducible with its original numbers.

## Independent numerical checks

The [regression test](check_box.py) uses the three orders and the Cartesian product of $s\in\{1.99,2,2.01\}$ and $t\in\{0.449,0.45,0.451\}$. In each of these 27 scenes it solves the visibility equation again by bisection at the point parameters. It compares the first 16 radial coefficients of $J$ from the [separate horizon poles](../../stage49/edge_jets.py) with the [algebraically paired expression](../parameter.py) at $z=0,0.1,5,16,30,31.999,32$.

For $f,k,F,G,R_0,R_1$ in the density transport, the test compares the first 14 coefficients at the edge with the Stage 49 series. At each of the six positive labels it also evaluates the original divided differences directly and verifies containment in the box polynomial with remainder. The two forms of the gradient ratio are compared there as well. All checks pass. These pointwise comparisons diagnose algebraic or transcription errors and contribute no assumption to the continuum proof.

~~~sh
python3.12 -B research/stage52/tube/check_box.py
~~~
