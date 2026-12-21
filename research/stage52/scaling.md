# Two onset probabilities and the Gamma law over the whole rectangle

## Certified distances and effective powers

Take the [uniform time-law rectangle](window.md) with $s\in[1.99,2.01]$ and $t=\tau_{\rm edge}\in[0.449,0.451]$. Use $G(y)=\operatorname{erf}\sqrt{y_+}$ and the two normalizations of the time deficit $D_t=X^{3/2}(n\tau_e-\mathsf t)$. The events $D_t\le I_e$ and $D_t\le 8$ both correspond to late times. For each centering $a=I_e,8$ use $b_a=B_t,4$ respectively and define

$$
P_a=\Pr(D_t\le a),\qquad
d_a=\sup_{y\in\mathbb R}\left|\Pr\!\left(\frac{D_t-a}{b_a}\le y\right)-G(y)\right|.
$$

For each row the two entries enclose **both** the probability and the distance in their respective column for every admissible spin and inclination. The width includes parameter variation, quadrature error, the physical reduction and the uniform signed remainder.

| $n$ | $P_{I_e}$ and $d_{I_e}$ | $P_8$ and $d_8$ |
| ---: | ---: | ---: |
| 2560 | $[0.09750100,0.09771993]$ | $[0.27376344,0.27442925]$ |
| 10240 | $[0.08093321,0.08110528]$ | $[0.22150056,0.22200563]$ |
| 40960 | $[0.06606401,0.06620949]$ | $[0.17898138,0.17939270]$ |

For $Q$ equal to any of these observables put $p_{\rm eff}=\log[Q(n)/Q(4n)]/\log 4$. Division of opposite unrounded endpoints gives

| Order comparison | Finite intercept | Limiting intercept |
| --- | ---: | ---: |
| 2560 to 10240 | $[0.13281,0.13597]$ | $[0.15116,0.15457]$ |
| 10240 to 40960 | $[0.14484,0.14797]$ | $[0.15209,0.15540]$ |

Each interval lies below $1/6$. In the finite-intercept column the two intervals are disjoint, so the effective exponent increases strictly across these two comparisons. At the limiting intercept they overlap. The bounds even permit independent choices of $s,t$ at successive orders. The [asymptotic law](../stage46/finite_bin_theory.md) takes fixed $s,t$ when interpreting a pure order exponent. The finite exponents quantify the size of the correction over this range.

## One- and two-term predictions

Set $w=(st/n)^{1/3}$, $T_*=2K_*/\sqrt{D_*}$, $B_R=(\sqrt{13/9}+\sqrt{33/29})/(2T_*)$. For $a=I_e$ take $v=0$ and for $a=8$ take $v=B_R$. The [two truncations](../stage49/distance.md#errors-of-the-first-two-asymptotic-truncations) are

$$
L_v=\frac{2}{3}\sqrt{\frac{T_*w}{\pi}}(1+v)^{3/2},
\qquad M_v=L_v\left[1-w\left(\frac{T_*(7-3v)}5+
\mathbf1_{v=B_R}\frac{3}{2T_*(1+B_R)}\right)\right].
$$

For $Q=P_a$ or $d_a$, the following strict one-sided errors hold throughout the rectangle at each listed order.

| Centering | Leading term | Through relative order $n^{-1/3}$ |
| --- | --- | --- |
| $I_e$ | $0<L_0-Q<0.657\,n^{-1/2}$ | $0<Q-M_0<0.544\,n^{-5/6}$ |
| $8$ | $0<L_{B_R}-Q<1.504\,n^{-1/2}$ | $0<Q-M_{B_R}<9.042\,n^{-5/6}$ |

The two terms bracket the actual onset probabilities in these windows. The estimate at $8$ is more sensitive to the finite radial intercept. Neither sign has been inferred for every larger order.

## Proof and computation

1. **Parameter correlation.** Split the interval of possible $X$ at each order into 128 closed subintervals. Use the [radial coefficient calculation](parameter.py) to restrict $A$, $B_t$, $I_e$, $\gamma_e$, $\delta$, $\varepsilon$, $\tau_e$ and $v_8=(8-I_e)/(B_t A)$ to each subinterval. The spin interval remains whole. The parameter expansions have their full-box remainder on each subinterval. Use the joint signed CDF error $E$ computed before this split. Interval subdivision in $X$ introduces no assumption of a uniform distribution of inclinations.

2. **Interval quadrature.** Write $r=A(v_a+u)+cP_*(u)$, where $v_{I_e}=0$, $v_8$ is the finite quantity above and $c=A/\tau_e$. Use the [signed integral](../stage49/distance.md#localization-on-the-real-line). For $a=I_e$ only $0<u<1$ contributes. For $a=8$ include also $-0.95<u<0$. Indeed $v_8+H/(8\tau_e)<0.95$ on every subinterval and $|P_*|\le H/8$. For each contributing sign use 384 panels with boundaries $l+(r_0-l)(j/384)^2$ on $[l,r_0]$. At a midpoint compute the primitive and its derivative by the validated amplitude inversion of [Stage 49, Section 6](../stage49/uniform_bound.md#6-including-the-quadrature-in-the-probability-intervals). Enclose $r'$ on the panel with $|P_*''|\le2K_* H$ and enclose $r$ by its midpoint and this derivative range. A completely negative panel gives zero. Where $r$ might meet zero, take the hull of zero and the signed integrand on the nonnegative portion, allowing the jump in the launch contribution. Else use the midpoint rule with error bounded by one fourth of the squared panel length times the radius of the derivative interval. All estimates hold at each fixed admissible parameter. Adding $[-E,E]$ gives the physical probability interval.

3. **Global comparison.** Apply the [localization proof](../stage49/distance.md#localization-on-the-real-line) separately on every subinterval, with $\Delta=0$ or $(8-I_e)/B_t$ and $\beta=1$ or $B_t/4$. The derivative comparison on $0\le y\le A/16$ has gap greater than four in all cases. The negative discrepancy for all $y$ and the positive discrepancy for $y\ge A/16$ are each strictly below the lower endpoint of the physical onset interval. At $y=0$ the probability is a lower bound on the supremum. Thus the distance has the same enclosure as the probability. No assertion that the exact physical maximum occurs precisely at the intercept is needed.

4. **Comparing truncations within subintervals.** Recover $i$ from the root $\Theta_i(X,0)=0$ using the polar amplitude in the [window proof](window.md). Write $u_0=c_i(i_*-i)/8=w^2-\kappa^2/(2w^4)$. The computation verifies $u_0>0$, so

$$
u_0\le w^2\le u_0+\frac{\kappa^2}{2u_0^2}.
$$

This enclosure retains the correlation between $w$ and the finite spherical edge. Compute $L_v-Q$ and $Q-M_v$ using this same subinterval of $X$, then bound both signs and scaled magnitudes. Take the union **after** the comparisons. Subtracting the final global probability and prediction intervals can lose the sign of a small residual.

The [program](scaling.py) records conservative extrema of every comparison in the [ledger](results/scaling.json). Extrema for different quantities can come from different subintervals. The [replay commands](window.md#replay) regenerate the inputs and verify the rounded claims.
