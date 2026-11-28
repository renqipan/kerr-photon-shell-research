# Timing across the moving subcritical screen edge

## Exact-order limit

Use $M=1$ in the geodesic equations and write $\mathsf t=\Delta t/M$ for dimensionless elapsed Boyer–Lindquist time. Let $\Delta\phi$ denote the unwrapped propagation lapse in the positive Mino-time orientation of [Stage 32](../stage32/phase_time.md). Keep the reference finite endpoints $R_s=10M$, $R_o=30M$, the ZAMO sky, and the exterior return band $q_c\ge0$, $0<w\le0.01$. Condition the solid angle on exactly $n$ polar turns with the same half-open convention. As in [Stage 37](../stage37/negative_matching.md), take $s=nb$ in a fixed compact positive interval, $b=\kappa^{1/3}$, $i=i_*+b^2\nu$, and

$$
L=g^{-1}(-c_i\nu)\longrightarrow\infty,\qquad b^2L\longrightarrow0.
$$

Let $x_e$ be the exact finite-spin spherical visibility edge, $\gamma_\kappa(x)$ the spherical instability per polar half-period, and $\ell_e=(n\gamma_\kappa'(x_e))^{-1}$ the radial concentration length. Write $\tau_\kappa(x)$ and $\varphi_\kappa(x)$ for the dimensionless time and unwrapped azimuth accumulated in one polar half-period at the spherical impacts and constant radius $1+x$. These are the standard spherical-orbit lapses. Define

$$
D_t=x_e^{3/2}\bigl[n\tau_\kappa(x_e)-\mathsf t\bigr],\qquad
D_\phi=x_e^{3/2}\bigl[n\varphi_\kappa(x_e)-\Delta\phi\bigr].
$$

Let $\beta$ be the signed vertical tangent-sky coordinate and $B_e^2=(\Delta_o/\mathcal R_{o,e})\,\Theta'_e\ell_e$ its Stage 39 scale. Under the conditional solid-angle measure of the **whole** reference shell,

$$
\left(\frac{\beta}{B_e},D_t,D_\phi\right)
\ \Longrightarrow\ \left(Y,\ 8+4Y^2,\ 4+2Y^2\right),
\qquad Y\sim N(0,1/2).
$$

The weak convergence holds along these joint limits with $s$ in the stated compact interval. The exact spherical lapses define the center. The fixed endpoints supply a two-leg radial excursion correction that survives on the fluctuation scale. The parabola specifies the leading time contrast across the vertical profile, including its intercept.

The normalized time deficit $\Xi_t=(D_t-8)/4$ has a $\mathrm{Gamma}(1/2,1)$ limit. Its limiting CDF is $\operatorname{erf}\sqrt{\xi}$ for $\xi\ge0$ and zero for $\xi<0$. The same probability describes the geometric arrival response to simultaneous emission in Boyer–Lindquist time on the reference sphere, with unit weight per selected ray in the sky integral. For a fixed $0<p<1$, the $p$-quantile of $\mathsf t$ is

$$
n\tau_\kappa(x_e)
-x_e^{-3/2}\left[8+4\left(\operatorname{erf}^{-1}(1-p)\right)^2+o(1)\right].
$$

The spread between fixed quantiles is of order $Mx_e^{-3/2}$ in coordinate time, whereas the center has order $Mn/x_e$. Their ratio tends to zero as $(n\sqrt{x_e})^{-1}$. The density singularity of the limiting arrival law comes from the square-root visibility fold. The limiting endpoint and slope have the same value for both polar signs. These are geometric solid-angle statements for a fixed-order ensemble. A spatially selective flash, an astrophysical autocorrelation, and a finite-spin pointwise maximum require their own analysis.

## Spherical lapse derivatives

Let $r_c=1+x$, $a=\sqrt{1-\kappa^2}$, $\ell=L_z/E$, and $z_{\rm p}=\cos\theta$. In the separated equations put $P=r^2+a^2-a\ell$, $\Delta=(r-1)^2-\kappa^2$. Use the two radial kernels

$$
K_j(r;\ell)=S_j(r)\frac{P}{\Delta},\qquad
S_t(r)=r^2+a^2,\qquad S_\phi(r)=a,
$$

and angular terms $A_t=a\ell-a^2(1-z_{\rm p}^2)$ and $A_\phi=\ell/(1-z_{\rm p}^2)-a$. A superscript $c$ denotes evaluation with spherical impacts at label $x$. The half-period lapses are $K_j^c(r_c)T_c+\int_{\rm half}A_j^c\,d\lambda$. Since $P_c(r_c)/\Delta(r_c)=2r_c/x$, the spherical kernels at $r_c$ have leading coefficients $k_t=4$, $k_\phi=2$ multiplying $1/x$.

On every bounded concentration interval $x=x_e+O(\ell_e)$, one has $x/x_e\to1$, $\kappa^2/x^3\to0$, and $T_c\to T_*$. The exact spherical impacts give $\partial_x\ell_c=O(x)$ and $\partial_x q_c=O(1)$. The polar turns are simple and stay away from the axis, so $T_c$ and the complete angular terms have bounded first derivatives after a regular polar-amplitude substitution. Thus, with $f_t=\tau_\kappa$ and $f_\phi=\varphi_\kappa$ and derivatives at fixed spin,

$$
x^2 f'_j(x)\longrightarrow-k_jT_*,
\qquad
\sqrt{x}\,\gamma'_\kappa(x)\longrightarrow T_* .
$$

The second formula also follows by differentiating $\gamma_\kappa=2T_c\sqrt{r_c(x+\kappa^2/x^2)}$. Hence if $Z_e=(x-x_e)/\ell_e$, the mean value theorem yields, uniformly for bounded $Z_e$,

$$
x_e^{3/2}n\,[f_j(x_e)-f_j(x)]=k_j Z_e+o(1).
$$

The physical anchor $x$ differs by $O(w)$ from the fixed spherical fold label $x_0$ used in the area proof. Their normalized difference is $o(1)$ on these same intervals.

## The radial excursion on both legs

At the exact event roots on a bounded concentration interval, Stage 37 gives $w\le C x^2 e^{-c n\sqrt x}$, with $n\sqrt x\to\infty$. The Mino lapse is $\Lambda=T(n+O(1))$. Smooth angular-period dependence near the limiting impacts gives $T-T_c=O(w)$ and a corresponding $O(w)$ change in the angular half-period integral. The incomplete polar segments contribute bounded angular integrals. The total angular lapse therefore differs from $n\int_{\rm half} A_j^c\,d\lambda$ by $O(1+n w)$, uniformly in the phase within the bin. Across both fixed radial legs, the actual and spherical impact kernels at the same $r$ differ by $O(w/x^2)$ because $r\ge r_t>r_c$ and $\Delta\gtrsim (r-1)^2$. Their integrated error times $x^{3/2}$ is $O(nw/\sqrt x)=o(1)$. Replacing $K_j^c(r_c)\Lambda$ by $nK_j^c(r_c)T_c$ introduces a scaled error $O(\sqrt x(1+n w))=o(1)$. The surviving difference from the spherical per-period lapse is consequently

$$
x^{3/2}\bigl[\mathsf t_j-nf_j(x)\bigr]
=x^{3/2}\sum_{R\in\{10,30\}}\int_{r_t}^{R}
\frac{K_j^c(r)-K_j^c(r_c)}{\sqrt{\mathcal R(r)}}\,dr+o(1),
\qquad (\mathsf t_t,\mathsf t_\phi)=(\mathsf t,\Delta\phi).
$$

The denominator still uses the **actual** radial potential and turn. Write $u=(r-r_c)/x$ and $p=(r_t-r_c)/x$. For each fixed $u>0$,

$$
\frac{\mathcal R(r_c+xu)}{x^3}\longrightarrow4u^2(1+u),\qquad
x[K_j^c(r_c+xu)-K_j^c(r_c)]
\longrightarrow-\frac{k_j u}{1+u}.
$$

For the first limit, the exact spherical potential is $(r-r_c)^2[\lambda_r^2+4r_c(r-r_c)+(r-r_c)^2]$ and the displacement terms vanish after division by $x^3$ since $w/x^2\to0$. For the second, use $P_c(r)=2r_c\Delta(r_c)/x+(r-r_c)(r+r_c)$, $\kappa/x\to0$, and $S_t(1)\to2$, $S_\phi(1)\to1$. For domination, on the fixed radial legs $\partial_r K_j^c(r)=O((r-1)^{-2})$ by the same identity, so the scaled numerator is bounded by $C u/(1+u)$. The scaled radial polynomial after division by $u-p$ has positive coefficients, with constant coefficient comparable to $p$ and linear/quadratic coefficients bounded below. These follow from the explicit root coefficients in Stage 37, or by differentiating its scaled quartic at $p$ with $p\asymp\sqrt w/x$. On $u\ge2p$ the denominator is consequently bounded below by $c u\sqrt{1+u}$, giving a majorant $C(1+u)^{-3/2}$. On $p\le u\le2p$ the contribution is bounded by $C\int_p^{2p}u/\sqrt{p(u-p)}\,du=O(p)$. This isolates the moving lower endpoint. The upper endpoints go to infinity in $u$ and the estimates are uniform on bounded $Z_e$, in the event phase and on both signs.

Each leg therefore contributes

$$
-\frac{k_j}{2}\int_0^\infty (1+u)^{-3/2}\,du=-k_j.
$$

The sum is $-2k_j$. It is unchanged by replacing either finite endpoint with another fixed endpoint strictly above the limiting horizon in this **radial calculation**. The distribution theorem stated here uses the reference shell and its existing area bounds. Together with the spherical derivatives, this gives $D_j=2k_j+k_j Z_e+o(1)$ on bounded concentration intervals.

## Passage to the full-shell law

Stages 37 and 39 yield the joint conditional limit $(\sigma,Z_e)\Rightarrow(\sigma_*,G)$, where $G$ is $\mathrm{Gamma}(1/2,1)$ and the independent sign $\sigma_*$ has equal probabilities. The actual observer projection satisfies $\beta/B_e=\sigma\sqrt{Z_e^+}+o(1)$ on bounded layer intervals, with $Z_e^+=\max(Z_e,0)$ to allow the $o(1)$ reanchoring at the fold. The relative area tail makes the omitted part arbitrarily small under the conditional measure. Insert a bounded continuous test on the triple, use the uniform estimates on bounded intervals, and then increase the interval. This proves the full-shell weak law, since $\sigma_*\sqrt G$ has density $e^{-y^2}/\sqrt\pi$. Quantile convergence follows from continuity and strict increase of the limit CDF on its probability support. No finite-spin rate or moment convergence of the deficit is used in the theorem.

## When the lowest-order timing center needs correction

Put $u=b^2L$ and $\tau_{\rm edge}=b^2L^{3/2}$. Stage 37 proves $x_e=u+K_eu^2+O(u^3+u^2L^{-3})$, where $K_e=(3-\sqrt3)/12$. Its spherical polar expansion gives $T_c(x_e)=T_*[1-2x_e/3+O(x_e^2+x_eL^{-3})]$. Write $I_j=\int_{\rm half} A_j^*\,d\lambda$ for the limiting complete angular integral at $(a,\ell,q)=(1,2,3)$. The kernels at $r_c$ are $4/x+8+O(x+\kappa^2/x)$ and $2/x+2+O(x+\kappa^2/x)$ for time and azimuth, respectively. Multiplying by the period and adding the angular integrals gives

$$
f_j(x_e)=\frac{k_jT_*}{u}+d_j+O(u+L^{-3}),\qquad
d_t=\left(\frac{16}{3}-4K_e\right)T_*+I_t,\qquad
d_\phi=\left(\frac{2}{3}-2K_e\right)T_*+I_\phi .
$$

Both corrections are positive, since $I_t,I_\phi>0$ at the limiting impacts. The identity $d_t-2d_\phi=4T_*+I_t-2I_\phi=\mathcal H_*$ recovers the co-rotating half-period coefficient of Stage 32 from this independent decomposition. For the deficit using the lowest-order center, $\widetilde D_j=u^{3/2}(k_j nT_*/u-\mathsf t_j)$, the exact relation and expansion give

$$
\widetilde D_j=\left(\frac{u}{x_e}\right)^{3/2}D_j
-s\tau_{\rm edge}d_j+O\!\left(s\tau_{\rm edge}(u+L^{-3})\right).
$$

Thus the lowest-order center gives the same fluctuation law in $1\ll-\nu\ll\kappa^{-4/9}$. If $\tau_{\rm edge}$ approaches a positive constant, the correction is of the same order as the fluctuation and must be retained. Dividing the uncorrected deficit by $\tau_{\rm edge}$ when it grows gives $-s d_j+o_P(1)$, with the deterministic $s$ of the actual sequence. The same scale marks the breakdown of uncorrected area matching in Stage 37. Exact spherical centering keeps the timing law through this scale.
