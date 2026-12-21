# How far is the uncorrected Gamma law from the physical distribution?

Use the three unmasked finite spins of the [uniform theorem](uniform_bound.md). Define $G(y)=\operatorname{erf}\sqrt{y_+}$, the unit-rate Gamma CDF of shape $1/2$, and $F_n$ as in that theorem. The two normalization choices correspond to

$$
\begin{aligned}
d_{\rm fin}&=\sup_{y\in\mathbb R}|F_n(y)-G(y)|,\\
d_{8}&=\sup_{y\in\mathbb R}|F_n((8-I_e)/B_t+y)-G(B_t y/4)|.
\end{aligned}
$$

Thus $d_8$ tests the law of $(D_t-8)/4$. The intercept probability gives a lower bound in either convention. The following argument puts the supremum inside the same interval as that probability. It does not locate an exact maximizer of the physical discrepancy.

| $n$ | $d_{\rm fin}$ | $d_8$ |
| ---: | ---: | ---: |
| 2560 | $[0.09759133,0.09762975]$ | $[0.27407726,0.27411568]$ |
| 10240 | $[0.08101642,0.08102220]$ | $[0.22174986,0.22175565]$ |
| 40960 | $[0.06613636,0.06613726]$ | $[0.17918650,0.17918740]$ |

For any of these distances or the corresponding threshold probabilities put $p_{\rm eff}(n)=\log[d(n)/d(4n)]/\log 4$. Dividing opposite interval endpoints before taking logarithms gives the following outward bounds.

| Orders | $p_{\rm eff}$ with $I_e,B_t$ | $p_{\rm eff}$ with $8,4$ |
| --- | ---: | ---: |
| 2560 to 10240 | $[0.13421,0.13456]$ | $[0.15280,0.15293]$ |
| 10240 to 40960 | $[0.14637,0.14644]$ | $[0.15373,0.15376]$ |

The exponents here are strictly below $1/6$. The difference between the two centerings persists at finite order. The [asymptotic onset argument](../stage46/finite_bin_theory.md) concerns an infinite sequence. Neither a fit to these three points nor extrapolation of the error constants is needed for this comparison.

## Errors of the first two asymptotic truncations

Let $t=(s\tau_{\rm edge}/n)^{1/3}$, $T_*=2K_*/\sqrt{D_*}$ and $B_R=(\sqrt{13/9}+\sqrt{33/29})/(2T_*)$. Use $v=0$ for the finite intercept and $v=B_R$ for the limiting intercept. Define the leading and two-term predictions by

$$
\begin{aligned}
L_v&=\frac23\sqrt{\frac{T_*t}{\pi}}(1+v)^{3/2},\qquad
M_v=L_v(1-c_v t),\\
c_v&=\frac{T_*(7-3v)}5+
  \mathbf1_{v=B_R}\frac{3}{2T_*(1+B_R)}.
\end{aligned}
$$

Indeed, in the tilted phase integral of [Theorem 2](../stage46/finite_bin_theory.md) the mean of $v+u$ under weight $\sqrt{(v+u)_+}$ is $3(1+v)/5$. The tilt $2T_*t\,u$ and the Gamma expansion $T_*t(v+u)/3$ give the first term of $c_v$. At the limiting intercept, $(8-I_e)/(B_t A)=B_R-t/T_*+O(t^2)$ because $I_e=8-4T_* B_R h+4h^2+O(h^3)$ and $h=t+O(t^3)$. Differentiating $(1+v)^{3/2}$ gives the extra term. Thus $M_v$ retains orders $n^{-1/6}$ and $n^{-1/2}$.

For $Q_v$ equal to either the physical probability at that intercept or its corresponding Kolmogorov distance, the [interval subtractions](results/distance.json) prove **both signs** on the three-point set at $s=2$, $\tau_{\rm edge}=0.45$.

| Centering | Leading overestimate | Two-term underestimate |
| --- | --- | --- |
| $I_e,B_t$ | $0<L_0-Q_0<0.654\,n^{-1/2}$ | $0<Q_0-M_0<0.516\,n^{-5/6}$ |
| $8,4$ | $0<L_{B_R}-Q_{B_R}<1.497\,n^{-1/2}$ | $0<Q_{B_R}-M_{B_R}<8.880\,n^{-5/6}$ |

At $n=40960$ the two-term errors are below $7.396\times10^{-5}$ and $1.273\times10^{-3}$, respectively. The larger error at $8$ arises despite the similar first relative coefficients $c_0\simeq1.7001$ and $c_{B_R}\simeq1.6582$. These bounds concern two scalar predictions. The much smaller [uniform remainder](uniform_bound.md) applies to the more detailed phase integral at every threshold.

## Localization on the real line

Write $(\Delta,\beta)=(0,1)$ or $((8-I_e)/B_t,B_t/4)$. At these points $0\le\Delta<A$ and $\beta\ge1$. Set $r=y+\Delta+Au+cP_*(u)$, $\sigma=\operatorname{sgn}u$ and $C(r)=e^{-r}\sqrt{r/\pi}(1/8+3r/4)$ for $r\ge0$. The signed approximation evaluated at $y+\Delta$ is

$$
S_n(y+\Delta)=\int_{-1}^1p_e(u)\mathbf 1_{r>0}
\left[(1-A\delta u/2)G(r)+\delta C(r)
+\sigma\varepsilon(2-3e^{-r})/\sqrt\pi\right]\,\mathrm du.
$$

Let $E$ be the certified uniform signed error, and $[L,U]$ the interval for $S_n(\Delta)$ expanded by $E$ on both sides. By the angular bounds in the uniform theorem, $P_*(\pm1)=0$, $|P_*'|\le H=2K_*m_*\sqrt{D_*}$ and $|P_*|\le H/8$. Thus the shift $\Delta+Au+cP_*(u)$ has density at most $d=\max p_e/(A-cH)$ and support $[\Delta-A,\Delta+A]$.

For $y\le0$ monotonicity of the physical CDF and $G(\beta y)=0$ give the upper bound $U$. At $y=0$ the discrepancy is at least $L$.

**Small positive thresholds.** Set $y_0=A/16$, $r_M=\Delta+A+y_0$ and $W=1+A\delta/2+\delta(1/16+r_M+3r_M^2/4)$. On $[0,y_0]$ a Lipschitz bound for $S_n(\Delta+y)$ is

$$
\mathcal B=d\left(2W\sqrt{r_M/\pi}+\varepsilon/\sqrt\pi\right)
+3\varepsilon/\sqrt\pi.
$$

Indeed, $G'=g_0$, $C'=g_0a_1$ and the integral of $g_0$ up to $r_M$ is bounded by $2\sqrt{r_M/\pi}$. The jump of the last integrand at $r=0$ costs at most $d\varepsilon/\sqrt\pi$ per unit displacement of the threshold, even across the change of polar sign. The remaining smooth derivative has modulus at most $3\varepsilon/\sqrt\pi$. The [interval calculation](distance.py) verifies $\mathcal B<g_0(y_0)$ in all six comparisons. Hence $G(\beta y)\ge G(y)\ge\mathcal B y$ here. Subtracting this from $S_n(\Delta+y)+E$ bounds the positive discrepancy by $U$.

**Larger positive thresholds.** For every $y$ the absolute difference of the signed integral from $\int p_e G(r)\,\mathrm du$ is bounded by

$$
R=A\delta/2+(7\delta/8+2\varepsilon)/\sqrt\pi.
$$

This follows by bounding both $\sqrt r e^{-r}$ and $r^{3/2}e^{-r}$ by one. For $y\ge y_0$, split $[-1,1]$ into 128 equal panels with masses $p_j$ under $p_e$ and right endpoints $b_j$. Decrease of $g_0$ on the positive half-line bounds the positive discrepancy by

$$
E+R+\sum_j p_j\left[G\left(y_0+(\Delta+Ab_j+cH/8)_+\right)-G(y_0)\right].
$$

**Negative discrepancy.** For $y\ge0$ the scale change costs at most $(\beta-1)\sup_y yg_0(y)=(\beta-1)/\sqrt{2\pi e}$. Only negative shifts can increase $G(y)-G(r)$. Put $D=A-\Delta$. Using $g_0(t)\le1/\sqrt{\pi t}$, the remaining contribution of the shifts is at most

$$
\frac{2d}{\sqrt\pi}\int_0^D
  \left(\sqrt y-\sqrt{(y-v)_+}\right)\,\mathrm dv
\le \frac{2\sqrt2\,d D^{3/2}}{3\sqrt\pi}.
$$

For $y\le D$ the integral is $D\sqrt y-2y^{3/2}/3$, maximized at $D/2$. For $y\ge D$ the integrand decreases in $y$. Adding $E+R$ and the scale cost gives the stated global bound on this sign.

Both the large-threshold positive bound and the negative bound are strictly less than $L$ in all six cases. The smallest margin occurs at $n=2560$ for the finite intercept, where the negative bound is below $0.094926$ and $L>0.097591$. This completes the enclosure. The [ledger](results/distance.json) stores each inequality and both finite-range exponent bounds. Run the [replay sequence](uniform_bound.md#7-replay-and-independent-checks) to regenerate it.

## Asymptotic consequence of localization

In the compact positive parameter windows of [Stage 46](../stage46/launch_correction.md), the same argument gives a sharper relation between the probability and the supremum,

$$
0\le d_K-F_n(\Delta)\le 2\sup_y|F_n(y)-S_n(y)|=O(h^4)
$$

for all sufficiently large orders. In particular $d_K=M_v+O(n^{-5/6})$ for both centerings. This asymptotic assertion supplies no common numerical starting order.

To see the strict margins, use $A\sim T_*h$, $\Delta/A\to v$, $d A\to1/2$, $R=O(h^2)$ and $\beta=1+O(h^2)$. The scale change can now have either sign. Its uniform cost is at most $|\log\beta|/\sqrt{2\pi e}$ by differentiation in the log scale. On $[0,y_0]$ use $\beta g_0(\beta y_0)$ for the minimum comparison slope. Multiplication by $\sqrt{\pi A}$ gives the limiting slopes $\sqrt{1+v+1/16}$ for the Lipschitz bound and $4$ for the Gamma lower bound. The strict inequality puts the positive discrepancy there below $S_n(\Delta)+E\le F_n(\Delta)+2E$.

For $y\ge y_0$ use the actual positive shift in the large-threshold estimate before panel subdivision. Divide by $\sqrt A$ and take the limit by dominated convergence. The resulting upper bound is

$$
\frac1{\sqrt\pi}\int_{-1}^{1}
\left[\sqrt{1/16+(v+u)_+}-1/4\right]\,\mathrm du
<\frac{2}{3\sqrt\pi}(1+v)^{3/2}.
$$

The strict inequality follows on the positive-measure set $v+u>0$. For the negative discrepancy the corresponding limit superior is at most $\sqrt{2}(1-v)^{3/2}/(3\sqrt\pi)$, also strictly less than the right-hand side for both $v$. The right-hand side is the limit of $F_n(\Delta)/\sqrt A$. All margins persist uniformly because the small corrections are uniform and the limiting constants depend only on the two fixed radii. Together with monotonicity below the intercept this proves the claim.
