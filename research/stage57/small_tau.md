# The singular small-$\tau_{\rm edge}$ limit of the arrival-time law

## Scope and scales

Use the unmasked exterior return, the two radii $R_s=10$, $R_o=30$, both polar signs and the notation of the [finite-bin expansion](../stage46/finite_bin_theory.md). Put $t=\tau_{\rm edge}$, $b=s/n$, $\kappa=b^3$, $L=(t/b^2)^{2/3}$ and $i=i_* - b^2(8L-4/L^2)/c_i$. Consider

$$
t=c_0 n^{-p},\qquad 0<p<2.
$$

The following asymptotics are uniform for $p$ in compact subsets of this open interval and $s,c_0$ in compact subsets of $(0,\infty)$. This assumption makes $L\to\infty$ at least as a positive power of $n$. It permits polynomial losses in the exponentially small physical-width estimates. It does not cover $L$ growing arbitrarily slowly or bounded $L$.

For the exact finite spherical edge $X$ define

$$
\begin{aligned}
h&=\sqrt X,\qquad \zeta=\kappa^2/X^3,\qquad
\ell_e=(n\gamma'_e)^{-1},\qquad \delta=\ell_e/X,\\
B_t&=-h^3\tau'_e/\gamma'_e,\qquad c=h^3/B_t,\qquad
A=c\tau_e,\qquad \varepsilon=A d_0\sqrt{\ell_e},\\
D_t&=h^3(n\tau_e-\mathsf t),\qquad Y=(D_t-I_e)/B_t .
\end{aligned}
$$

Here $\tau(x)$ is the finite spherical time per half-period. The intercept $I_e$ includes both radial legs. The conditional CDF of $Y$ is $F$. Use the signed integral $S$ and positive completion $F_+$ of [Stage 46](../stage46/launch_correction.md) with the same finite coefficients. The [finite interval theorem](order_range.md) concerns a separate rectangle around $t=0.45$.

Three conclusions explain the nonuniformity.

1. The corrected laws have errors of exact order $\delta^2\sim n^{-4/3}/[T_*^2(st)^{2/3}]$. A common constant multiplying $n^{-4/3}$ cannot extend down to $t=0$.
2. In the distance to the uncorrected Gamma law, the shift of the fold competes with an interior radial correction. The two have equal order at $p=1$.
3. The onset at the limiting intercept $8$ undergoes another change at $p=11/7$. It is caused by the finite-spin radial integral. The onset at the actual $I_e$ has no such change.

These are asymptotic statements. Their error terms supply no universal minimum order. The [critical path](critical_path.md) treats the separate endpoint $p=2$.

## 1. Edge expansions with two small parameters

Write $H=(st/n)^{1/3}$, so $b^2 L=H^2$. In the edge equation, near $x=H^2$, the spherical potential is

$$
\Theta_i(x,0)=8x-4\kappa^2/x^2-(8H^2-4\kappa^2/H^4)+O(H^4).
$$

This follows by Taylor expansion of the explicit impacts, using $\kappa^2/H^6=L^{-3}=o(1)$ and $i-i_*=O(H^2)$. The derivative is $8+o(1)$. Therefore $X=H^2[1+O(H^2)]$. The spherical polar factors are smooth at the limiting impacts. With $e=h^2+\zeta$ one has

$$
\begin{aligned}
\gamma_e&=2T_*h[1+O(e)],\qquad
\gamma'_e=T_*h^{-1}[1+O(e)],\\
\tau_e&=(4T_*/X)[1+O(e)],\qquad
B_t=4+O(e),\qquad A=T_*h[1+O(e)],\\
\delta&\sim(n T_* h)^{-1},\qquad
\zeta\sim (sT_*\delta)^6,\qquad h^2/\delta\sim s T_* t .
\end{aligned}
$$

In particular $e=o(\delta)$ and $\varepsilon=O(h^2\sqrt\delta)$. On $X\le x\le2X$, replace $h$ by $\sqrt x$ and $\zeta$ by $\zeta_x=\kappa^2/x^3$ in the spherical estimates. The relative remainders for $\gamma$ and $\tau$ persist under any fixed number of $x\partial_x$ derivatives at fixed spin. Indeed $\lambda=2\sqrt{(1+x)x(1+\zeta_x)}$ and the polar arguments are smooth functions of $x,\zeta_x$ there. The finite intercept of the log-width relation is

$$
\mathcal A(x)=64x^2[1-2T_*B_R\sqrt x+O(x+\zeta_x)],\qquad
B_R=\frac{1}{2T_*}\sum_{R=10,30}\sqrt{1+\frac4{R-1}} .
$$

The explicit two-leg factors in the [physical reduction](../stage49/tube/reduction.md) give this expansion, also under log differentiation. The spherical observer-potential secant differs from its edge derivative by $O(e\,|x-X|/X)$.

For the time intercept we need the first spin-dependent term,

$$
I(x)=8-4T_*B_R\sqrt{x}-\frac43\zeta_x+O(x+\zeta_x^2).
$$

To see it, use the [scaled leg integral](../stage46/finite_bin_theory.md#3-two-radial-legs-and-the-endpoint-constant) in $v=(r-1)/x$. The scaled numerator is $4(1-1/v)+O(x(1-1/v))$ on $1\le v\le(R-1)/x$. The finite-spin kernel change is $O(\kappa^2/x^2)=O(x\zeta_x)$ before subtraction, with the same derivative bound near $v=1$. The denominator after removal of $v-1$ is

$$
\sqrt{4(1+x)(v+\zeta_x)+x(v-1)^2}.
$$

Its square is $v(4+xv)+4\zeta_x$ up to a relative $O(x)$ error. The zero-spin part of the resulting integral is $2\sqrt{4+x}-2\sqrt x\sqrt{1+4/(R-1)}$ per leg. Expanding the reciprocal square root in $\zeta_x$ gives the linear contribution

$$
-8\zeta_x\int_1^{(R-1)/x}\frac{\mathrm dv}{v[v(4+xv)]^{3/2}}
=-\frac23\zeta_x+O(x\zeta_x).
$$

The estimate uses the bound $C xv$ for the variation of $(4+xv)^{-3/2}$ and integrates $v^{-5/2}$ on the omitted tail. The quadratic remainder is bounded by a constant times $\zeta_x^2 v^{-7/2}$. The integrated estimates retain their orders after a log derivative, by the same integrable majorants and evaluation of the upper endpoint. Summing two legs gives the claim.

## 2. A nonzero second radial correction

Let $g_0(q)=e^{-q}/\sqrt{\pi q}$ for $q>0$. Set the products $g_0 R$ and $g_0 R_+$ below to zero on $q\le0$, including their continuous values at zero. Define

$$
R(q)=\frac{377q+582q^2+100q^3-72q^4}{256},
\qquad
R_+(q)=-\frac{415q+266q^2+60q^3+72q^4}{512}.
$$

**Theorem.** Uniformly over all real thresholds,

$$
\begin{aligned}
F(y)-S(y)&=\delta^2 g_0(y)R(y)+o(\delta^2),\\
F(y)-F_+(y)&=\delta^2g_0(y)[R(y)-R_+(y)]+o(\delta^2).
\end{aligned}
$$

At $y=1$ the respective coefficients of $\delta^2$ are $987\exp(-1)/(256\sqrt\pi)$ and $2787\exp(-1)/(512\sqrt\pi)$. Thus both suprema have strictly positive limiting ratios to $\delta^2$.

### Joint density and time

Use $z=(x-X)/\ell_e$, $-1<u<1$, $\sigma=\operatorname{sgn}u$ and $p_e(u)=\gamma_e e^{-\gamma_e u}/(2\sinh\gamma_e)$. The [moving-edge estimates](../../manuscript/appendices.tex) and the log-width argument of [Stage 46](../stage46/finite_bin_theory.md) apply on $0\le z\le K\log n$. Here $nh$ grows polynomially, $\delta\log n=o(1)$, and $n(\sqrt{x}-\sqrt X)$ is comparable to $z$ in the retained region. The near tail beyond the cutoff is a polynomial times an exponential in this latter variable. The farther sheet decays exponentially in $n$. Choosing $K$ large enough makes the omitted relative mass $O(n^{-N})$ for any fixed $N$. On the retained chart $w/x^2\lesssim\exp(-c_1nh)$ with $c_1>0$, so errors in the spherical replacement, including endpoint and phase errors, are smaller than any power of $n^{-1}$. One can use the threshold comparison in the [tube proof](../stage49/tube/reduction.md) because every lost factor in $1/h$ or $n$ is polynomial.

Write $P(z)$ for a fixed polynomial majorant in $1+z$ whose coefficients can change. In the remaining proof terms denoted by $o(\delta^2)P(z)$ decay relative to $\delta^2$ by a positive power of $n$ on the stated compact sets. Expand the log-density factors with $x=X(1+\delta z)$. The radial prefactor and exponential, after dividing out the edge factors, are

$$
\begin{aligned}
\mathcal A(x)\gamma(x)/(\mathcal A_e\gamma_e)
 &=(1+\delta z)^{5/2}-A\delta B_R z+o(\delta^2)P(z),\\
n[\gamma(x)-\gamma_e]
 &=z-\delta z^2/4+\delta^2 z^3/8+o(\delta^2)P(z).
\end{aligned}
$$

The exact first derivative defines $\ell_e$, and errors in higher derivatives cost $O(e\delta)$. The smooth sky and secant ratios differ from one by $O(e\delta P(z))$. The launch offset $d=d_0\sqrt{\ell_e z}[1+O(eP(z))]$ gives the remaining factor

$$
\exp[-(\gamma-\gamma_e)u+\sigma\gamma d]
=1-A\delta u z+2\sigma\varepsilon\sqrt z+o(\delta^2)P(z).
$$

In particular the terms $A\delta$ and $\varepsilon$ are retained independently of their relative size. Before normalization the two purely radial coefficients are

$$
a(z)=5z/2+z^2/4,\qquad
b_2^{\rm dens}(z)=15z^2/8+z^3/2+z^4/32 .
$$

Their $g_0$ means are $\mu_1=23/16$ and $\mu_2=1305/512$. Since both the sign and $u$ have $p_e$ means $O(h)$ and $h\varepsilon=o(\delta^2)$, the normalized density relative to $g_0(z)p_e(u)$ is

$$
1+\delta a_c(z)+\delta^2 b_c(z)
+A\delta[B_R/2-(B_R+u)z]+2\sigma\varepsilon\sqrt z+o(\delta^2)P(z),
$$

where $a_c=a-\mu_1$ and $b_c=b_2^{\rm dens}-\mu_1a_c-\mu_2$.

The radial lapse and intercept give the increasing transport

$$
\begin{aligned}
q&=z+\delta b_1(z)+\delta^2 b_2(z)+A\delta(B_R+u)z,\\
b_1(z)&=-z^2-3z,\qquad b_2(z)=z^3+15z^2/4 .
\end{aligned}
$$

Indeed $c n(\tau_e-\tau(x))=z-\delta z^2+\delta^2 z^3+o(\delta^2)zP(z)$. The centered intercept contributes $[(1+\delta z)^{-3/2}I(x)-I_e]/B_t$. Section 1 gives $-3\delta z+15\delta^2z^2/4+A\delta B_R z+o(\delta^2)zP(z)$. The phase-dependent radial lapse contributes $A\delta u z$ beyond $-Au$. These estimates use $e=o(\delta)$, so the radial spin term in the centered difference is negligible.

With $P_*$ the limiting periodic time primitive, the resulting time is

$$
Y=q-Au-cP_*(u)+\sigma\varepsilon\sqrt q
+o(\delta^2)(q+\sqrt q)P(q)+O(h^3e).
$$

Here the launch error is $O(\varepsilon(\delta+e)\sqrt q P(q))$, and the terminal primitive changes by $O(h^3e)$ since the finite angular data are smooth near the limiting impacts. In particular the latter bound does not require smoothness in the launch displacement at the fold.

### Transport and threshold control

Under the purely radial transport the second-order CDF coefficient for $y>0$ is

$$
\int_0^y g_0 b_c\,\mathrm dz
+g_0(y)\left[b_1 b_1'-b_2-a_c b_1\right]_{z=y}
+\tfrac12 g_0'(y)b_1(y)^2
=g_0(y)R(y).
$$

This follows by expanding the inverse endpoint. One check is $\int_0^y g_0 b_c=g_0(y)(-247y/256-389y^2/128-39y^3/64-y^4/32)$. The first density coefficient becomes $a_1(q)=1/16+q-3q^2/4$. In density, the linear dilation $A\delta(B_R+u)z$ adds $A\delta(B_R+u)(q-1/2)$ and cancels the endpoint dependence. Hence relative to $g_0(q)p_e(u)$ the transported density is

$$
1+w(q,u)+\delta^2\frac{(g_0R)'(q)}{g_0(q)}+o(\delta^2)P(q),
\qquad
w=\delta a_1(q)-A\delta u/2+2\sigma\varepsilon\sqrt q .
$$

The expansion is uniform down to the fold in this relative form. Inverting $q=z[1+O(\delta P(z))]$ leaves a smooth ratio $\sqrt{q/z}$. The Jacobian and the exponential factor also have Taylor remainders bounded by polynomial multiples of $o(\delta^2)$. Differentiating the displayed radial CDF identity gives the same second-order coefficient by the inverse-function formula. The integrated error is $o(\delta^2)$.

The discarded time errors cost $o(\delta^2)$ uniformly at a threshold. For the constant $O(h^3 e)$ error fix $q$ and use $A+cP_*'(u)\asymp A$ on each sign. Its cost is $O(h^2 e)=o(\delta^2)$. For the other error put $r=\sqrt q$. On $2\varepsilon\le r\le1$ the derivative of $r^2+\sigma\varepsilon r$ is at least $r$. If $r_1<r_2$ can both change the same threshold decision, the difference in this quadratic is at least $(r_2-r_1)r_2/2$ and at most $o(\delta^2)r_2$. The density in $r$ is bounded there. For $r\le2\varepsilon$ use the phase slope again, giving $o(\delta^2)\varepsilon/A=o(\delta^2)$. For $r\ge1$ sum the analogous unit-interval bounds against the exponentially decaying density.

For the second-order term the time may now be replaced by $q$ alone at cost $o(\delta^2)$, by uniform continuity of the integral of its absolute density and truncation of its exponential tail. For $1+w$, the [small-turn calculation](../stage46/launch_correction.md#the-small-negative-sign-turn) gives $S$ with uniform cost

$$
O\left(\varepsilon^2/\sqrt A+\varepsilon^3/A+
                 (\delta+\varepsilon)\varepsilon\right)=o(\delta^2).
$$

Finally $\int w g_0 p_e=o(\delta^2)$ and $\int a_1^2g_0/4=13/32$. The normalized density of the positive completion therefore adds $\delta^2(a_1^2/4-13/32)$ to $1+w$ up to integrated $o(\delta^2)$. Its CDF contribution is $\delta^2g_0 R_+$. This proves the theorem.

## 3. Two competing contributions to the Gamma distance

Define $G(y)=\operatorname{erf}\sqrt{y_+}$ and $C(y)=e^{-y}\sqrt{y/\pi}(1/8+3y/4)$ for $y>0$, zero otherwise. Put

$$
\Phi(v)=\frac{2}{3\sqrt\pi}
\big[(v+1)_+^{3/2}-(v-1)_+^{3/2}\big],\qquad
y_m=\frac{4+\sqrt{19}}6,\qquad C_m=C(y_m).
$$

For the finite intercept let $(\Delta,\beta,v)=(0,1,0)$. For the limiting intercept use $((8-I_e)/B_t,B_t/4,B_R)$. In either convention the distance satisfies

$$
\sup_y|F(y+\Delta)-G(\beta y)|
=\max\{\sqrt A\,\Phi(v),\,\delta C_m\}+o(\sqrt A+\delta).
$$

To prove the formula, use the signed approximation from Section 2. The change of phase density to $1/2$ costs $O(h)$. The change in the comparison scale costs $O(e)$ because $y g_0(y)$ is bounded. The angular primitive and replacing $\Delta$ by $Av$ jointly cost $O(h+\sqrt\zeta)$ by the global square-root modulus of $G$. The function $C$ is bounded and uniformly continuous, so its shift costs $o(\delta)$ after multiplication by $\delta$. All other corrections to the signed formula are $o(\sqrt A+\delta)$. The discrepancy becomes

$$
\frac12\int_{-1}^1[G(y+A(u+v))-G(y)]\,\mathrm du+\delta C(y)
+o(\sqrt A+\delta).
$$

For the first term the positive and negative parts are bounded by $\sqrt A\,\Phi(v)$ and $\sqrt A\,\Phi(-v)$ respectively, using the decreasing Gamma density on the positive half-line. The larger positive bound is attained to first order at $y=0$. Outside any fixed neighborhood of zero this term is $O(A)$. On a shrinking neighborhood the second term is $o(\delta)$ by continuity and $C(0)=0$. Equivalently, first work with a fixed neighborhood and then let its radius tend to zero. Since $C'=g_0a_1$, the second term attains its maximum at $y_m>0$. Testing $0$ and $y_m$ supplies matching lower bounds.

The ratio of the two scales is

$$
\frac{\delta}{\sqrt A}\sim\frac{1}{T_*^{3/2}\sqrt{snt}} .
$$

For $p<1$ the leading discrepancy is at the fold. For $p>1$ it comes from the interior radial distortion and is independent of the centering to leading order. At $p=1$ the larger coefficient determines the result. This distinction would be missed by a comparison only at the intercept.

## 4. Separating the two onset probabilities

For the actual intercept, uniformly for bounded $v$,

$$
F(Av)=\sqrt A\,\Phi(v)+o(\sqrt A).
$$

The proof is local and does not use an absolute $o(\delta)$ error as a relative error in the onset. With $z=Ar$ the joint density on each bounded $r$ interval divided by $\sqrt A$ tends to $1/(2\sqrt{\pi r})$. The time divided by $A$ tends to $r-u$. Indeed the relative radial displacement is $O(\delta)$ there, $cP_*(u)=O(h^3)$, and the launch contribution divided by $A$ is $O(\varepsilon/\sqrt A)=o(1)$. A fixed sufficiently large bound on $r$ suffices for bounded $v$ since the transported radial coordinate is uniformly comparable to $z$ on the retained chart, and the launch contribution is bounded by $C\varepsilon\sqrt z$. Integrating gives $\Phi$. The inverse square-root majorant and continuity of $\Phi$ give uniformity on compact sets.

At $8$ there is a positive additional shift. Section 1 gives

$$
\Delta=\frac{8-I_e}{B_t}=T_*B_R h+\frac13\zeta+o(h+\zeta).
$$

Using $z=(h+\zeta)r$ in the same argument gives the uniform formula

$$
\Pr(D_t\le8)=\frac1{\sqrt\pi}\int_{-1}^1
       \sqrt{(\Delta+Au)_+}\,\mathrm du+o(\sqrt{h+\zeta}).
$$

Indeed the angular and launch terms divided by $h+\zeta$ are bounded by $O(h^2+\varepsilon/\sqrt h)=o(1)$ in this calculation. Uniform continuity in the normalized shift and bin width follows from the square-root modulus. Since

$$
\frac{\zeta}{h}\sim s^{11/3}c_0^{-7/3}n^{(7p-11)/3},
$$

three cases follow for a fixed exponent.

| Range | Leading probability at $8$ |
| --- | --- |
| $0<p<11/7$ | $\sqrt A\,\Phi(B_R)$ |
| $p=11/7$ | $\sqrt A\,\Phi(B_R+s^{11/3}c_0^{-7/3}/(3T_*))$ |
| $11/7<p<2$ | $2\sqrt{\zeta/(3\pi)}$ |

For the exact intercept $I_e$ the leading probability remains $\sqrt A\,\Phi(0)$ throughout. The late change of scale at $8$ is compatible with Section 3 because $\sqrt\zeta=O(\delta^3)$. Its effect is smaller than the interior discrepancy in that regime.

## 5. Numerical checks along shrinking paths

The [numerical experiment](decay.py) evaluates the finite spherical CDF by [phase-boundary quadrature](../stage46/validation/boundary.py) with a deeper radial grid. It uses $s=2$, $c_0=1$ and 15 pairs $(p,n)$. The [data](results/decay.json) include the ratio of the discrepancy at $y_m$ to the finite-intercept onset,

$$
Q=\frac{F(y_m)-G(y_m)}{F(0)} .
$$

Only this section uses the finite spherical calculation as a numerical proxy for $F$. The analytic result above controls the asymptotic replacement. The finite error bound in [the order-range theorem](order_range.md) does not apply along these shrinking paths.

| $p$ | First to last $n$ | $Q$ first to last | $\Delta/A$ at last $n$ | Signed residual ratio | Positive residual ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| $0.8$ | $10^6$ to $10^{10}$ | 0.0690 to 0.0272 | 0.93409 | 1.00021 | 1.00015 |
| $1$ | $10^6$ to $10^{10}$ | 0.2789 to 0.2721 | 0.93409 | 1.00098 | 1.00072 |
| $1.4$ | $10^{10}$ to $10^{14}$ | 27.88 to 172.16 | 0.93410 | 1.00336 | 1.00245 |
| $11/7$ | $10^{13}$ to $10^{17}$ | 1459 to 19745 | 4.42004 | 1.00793 | 1.00577 |
| $1.65$ | $10^{14}$ to $10^{18}$ | 10237 to 196334 | 6956.31 | 1.01700 | 1.01238 |

The last two columns divide the observed differences at $y=1$ by the respective $\delta^2$ terms in Section 2, at the largest order in each row. The numerator calculations use the [signed quadrature](../stage46/refined_cdf.py) and [positive quadrature](../stage46/probability.py). The cases distinguish radial and fold domination and exhibit the later threshold shift. In the last row convergence of the residual ratios remains visibly incomplete.

At the smallest $X$ subtracting a machine-precision estimate of $I_e$ from 8 would corrupt $\Delta/A$. The script computes this difference separately in high precision. In the exact subtracted kernel set $\rho=1/\sqrt v=\sqrt X\sinh u$ so each leg has finite limits $\operatorname{asinh}(1/\sqrt{R-1})$ and $\operatorname{asinh}(1/\sqrt X)$. The calculation uses 75 decimal digits for this integral and 55 in the comparison run. The phase solver still uses double precision. The radial grid extends to log displacement $44-\log X$ and uses 24 versus 16 nodes per subinterval, with 28 versus 16 outer nodes per subinterval. The tail cutoff in $\sqrt z$ increases from 7 to 9. The largest absolute change of the five reported normalized diagnostics recorded as ratios in the script is below $3.3\times10^{-8}$. This measures refinement sensitivity. No interval claim is made for these 15 numerical comparisons.

The [algebra check](check_decay.py) verifies the two second-order polynomials with exact rational arithmetic and checks the archived numerical ratios. The first command below regenerates the numerical data. The second can also run alone against the archive.

~~~sh
python3.12 -B research/stage57/decay.py
python3.12 -B research/stage57/check_decay.py
~~~
