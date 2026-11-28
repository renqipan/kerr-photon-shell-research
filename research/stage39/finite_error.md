# An effective full-shell error budget on a negative-overlap window

Take the reference observer and source $(R_o,R_s)=(30,10)$, $q_c\ge0$, the outward band $0<w\le0.01$, $b=1/1280$ and $n=2560$. Set $\tau=b^2L^{3/2}$ and $i=i_*-b^2g(L)/c_i$. We certify the finite-factor edge approximation $G_{\rm fe}$ from [Stage 37](../stage37/negative_matching.md) at the archived representative $\tau=0.45$ and on a narrow closed window $0.449\le\tau\le0.451$ at this spin and order. All statements concern the exact order and both signs. Finite intervals are computed with outward Arb arithmetic. The floating reference solver is used for a separate comparison.

## Necessary width and complete label coverage

For clarity denote the actual displacement from the spherical anchor by $y=r-r_c$, the width by $w$, and the exact radial polynomial by $\mathcal R$. Write $h=x+\kappa^2/x^2$, $\zeta=\kappa^2/x^3$, and set $\gamma=\lambda T_c$ with $\lambda^2=4r_ch$. The necessary global bound $w\le989157765 b^4$ follows from the radial and period estimates in [Stage 21](../stage21/quantitative_progress.md#a-global-necessary-physical-width), using $n=2/b$ and $N=\Lambda/T\ge n-1$ at any admitted event.

For $x\le0.004$, $\ell\ge2-x^2$ on the positive normal band. Also $q\le (3+8x+6x^2)(1+0.01x/2)^2/a^2$. Substituting the upper $x$ endpoint gives a strictly negative upper $\Theta_i$, so this region is invisible. On $0.004\le x\le0.1$ the radial graph and period part of the [Stage 21 certificate](../stage21/growing_tail.py) gives $w\le h^2 A\exp(-c n\sqrt h)$ for the archived $A,c$. This step uses $\zeta<64^{-6}$ and $n\sqrt h>128$. The radial graph and period bounds use $x,w,\zeta$ only, independently of inclination. No angle-dependent screen, event-phase or BV bound from that certificate is invoked here. Substitution gives

$$
\epsilon=\frac{w}{x^2}<10^{-72},\qquad w<10^{-74}.
$$

Throughout this strip $\Theta_x>7$ and $|\Theta_w|<10$ in the admitted small-width tube. Interval guards also cover $T,W,V,K$ and their $x,w$ derivatives, using the same exact polar representation as the source calculation. In the fixed spherical fold label $x_0$ the equation $\Theta_i(x,w)=\Theta_i(x_0,0)$ has a unique local solution with $|x-x_0|\le2w$, by the intermediate value theorem and the two strict derivative bounds. Both endpoints of this bracket are physical on the compared core. The observer fold at $x_0=x_e$ has zero solid-angle slice. To handle a parameter cell in $\tau$, bracket its two spherical edges at the two extreme inclinations. The derivative $\partial_i\Theta_i(x,0)>0$ on the edge bracket is checked by Arb, so all intermediate edges lie in their hull.

## Finite endpoint intercept error

At fixed $x$ in the near region, define $d=\sqrt{k_1}/\lambda$ with $k_1=4r_c^{3/2}x(1-\kappa^2/x^2)$, and let

$$
A_0(x)=\frac{4 f(10-r_c) f(30-r_c)}{d^2},\qquad
f(y)=\frac{2\lambda^2 y}
{\lambda\sqrt{\lambda^2+4r_cy+y^2}+\lambda^2+2r_cy}.
$$

The finite intercept $A_0$ retains both declared endpoints. Here is an explicit error bound for $\lambda\Lambda-\log(A_0/w)$. Set $Y=y/x$, $B_0=\lambda^2/x$, $p=(r_t-r_c)/x$ and $Y_m=10^{-9}$. Divide $\mathcal R$ by $x^3$ and write it as

$$
xY^4+4r_cY^3+(B_0+e_2)Y^2+e_1Y-(k_1/x)\epsilon+e_0.
$$

The exact normal-band coefficients give $|e_2|\le5x\epsilon$, $|e_1|\le5\epsilon$, and $|e_0|\le2x\epsilon^2$. Moreover $4\le B_0<4.5$, $0.9<d<1.2$. At $Y=d\sqrt\epsilon(1\pm10\sqrt\epsilon)$ the first quadratic and constant terms have opposite signs with magnitude at least $60\epsilon^{3/2}$, while the other terms are bounded by $20\epsilon^{3/2}$. The derivative is positive at the bracket and stays positive beyond its upper endpoint by the positive quadratic, cubic and quartic coefficients. Thus the larger root lies in the bracket and its quotient has positive coefficients. In particular $p\le p_{\max}=2\sqrt{\epsilon_{\max}}$ and $\epsilon\le1.3p^2$.

For each leg on $p\le Y\le Y_m$ set $Y=p+t^2$. Relative to $B_0(2p+t^2)$ the error of the positive root quotient is at most $8p+2t^2$. Indeed the constant coefficient differs from $2B_0p$ relatively by at most $5p$, the quadratic coefficient differs from $B_0$ relatively by at most $4p$, and the remaining coefficients satisfy $C\le4.5$ and sextic coefficient $x\le0.1$. The lapse error from replacing the root quotient by the quadratic is then at most $32p(1-\log p)+4 Y_m$. The quadratic primitive is $\operatorname{arcosh}(Y_m/p)$, within $2(p/Y_m)^2$ of $\log(2Y_m/p)$. On the rest of the leg the relative change of the polynomial from its spherical value is at most $4\epsilon/Y_m^2$. The exact spherical integral there is $\log[f(R_j-r_c)/f(xY_m)]\le\log(20/Y_m)$. The bound on $f$ follows from $0<f(y)\le\lambda^2/r_c<5x$ and $|\log[f(xY_m)/(xY_m)]|\le2Y_m$ from the exact quotient. These bounds give a normalized outer-lapse error below $8\epsilon Y_m^{-2}\log(20/Y_m)$. Finally replacing $p$ by $d\sqrt\epsilon$ costs at most $20\sqrt\epsilon$ per leg. Summing with $\epsilon_{\max}=10^{-72}$ gives an upper below $1.21\times10^{-8}$ for the two-leg discrepancy. The implementation reserves $\eta_{\rm end}=10^{-6}$ for this term.

## Exact event-bin inversion

Let $\gamma_0=\gamma_\kappa(x_0)$, $\widetilde A=A_0(x_0)$ and $\varphi^0_\sigma$ the spherical observer phase at fixed $\Theta_i(x_0,0)$. In the equation for the true event use the actual period, not a derivative or monotonicity assumption for $\Lambda$ alone. The logarithmic endpoint comparisons follow from the intercept estimate:

$$
\left|\gamma_0(N-n)+\log\frac{w}{\widetilde A e^{-n\gamma_0}}\right|
\le \eta_{\rm end}+\eta_{\rm inv},
$$

where $\eta_{\rm inv}=10^{-9}$ also budgets the phase change multiplied by $\gamma_0$. More precisely, the error through the clock uses $(\gamma_0-\lambda(x)T(x,w))N$ and $\log A_0(x)-\log A_0(x_0)$. The guarded period derivatives and $|x-x_0|\le2w$ give $|\gamma_0-\lambda T|\le2\times10^4w$. The derivative $\lambda_x/\lambda=(1/r_c+h_x/h)/2$ is bounded by 130 on this strip. The exact formula for $d^2=r_c^{1/2}(1-\kappa^2/x^2)/(1+\zeta)$ and positive denominator of $f(R_j-r_c)$ give $|(\log A_0)_x|\le10^4$. For the phase use the complementary form with fixed $\sqrt{\Theta}$, amplitude $H\sqrt{\Theta}<0.8$, $W>5$, $V>0.4$, and the guarded derivatives. The arcsine derivative is at most $5/3$ and the elliptic integral derivative follows by differentiating its positive integral. Together these give phase drift below $2\times10^4w$. These estimates consume less than $10^{10}w$ in log units for $N\le2n$, hence less than $\eta_{\rm inv}$. Every actual event has $N\le n+1$. The inner trial bands also have $w/x^2<10^{-72}$ since $A_0/x^2<400$, $\gamma_0>0.1$, and $n=2560$. On those trial bands the intercept estimate itself gives $N<2n$, using the positive lower period and the bound for its change. Thus the necessary and sufficient bounds are both available without assuming an inverse before bracketing.

Write $j_-=0,j_+=1$ and $\varphi^0_\sigma=1/2+\sigma d_0$. The exact bin uses $n+j_\sigma-1/2\le N+\varphi_\sigma<n+j_\sigma+1/2$. If $U_\sigma=\gamma_0(\varphi_\sigma^0-j_\sigma+1/2)$ and $D_\sigma=U_\sigma-\gamma_0$, it contains the width interval between $\widetilde A e^{-n\gamma_0+D_\sigma+\eta}$ and $\widetilde A e^{-n\gamma_0+U_\sigma-\eta}$, and is contained in the enlarged interval with the signs of $\eta$ reversed. Here $\eta=\eta_{\rm end}+\eta_{\rm inv}$. Endpoint ties have zero width measure. The containment applies even if an interior event set were disconnected. Per sign the width lies between the central width times the following bounds

$$
M_+(\eta)=\frac{e^\eta-r e^{-\eta}}{1-r},\qquad
M_-(\eta)=\frac{e^{-\eta}-r e^\eta}{1-r}
$$

with $M_+$ the upper and $M_-$ the lower multiplier, with $r=e^{-0.1}$ from the guarded lower $\gamma_0$. For the two signs the exact central factor is
$[(e^{\gamma_0(1-d_0)}+e^{\gamma_0 d_0})(1-e^{-\gamma_0})]$. It tends to $2\sinh\gamma_e$ at the edge. The two budget terms and their combined multipliers are recorded separately.

## Finite edge integration and the far bound

Set $x_0=x_e+\ell_e z^2$, where $\ell_e=(n\gamma'_e)^{-1}$. The exact visibility square root cancels after substituting the positive divided difference $\big(\Theta_i(x_0,0)-\Theta_i(x_e,0)\big)/(x_0-x_e)$. The divided difference is evaluated algebraically before taking intervals. The Jacobian ratio $\Theta_x(x_0,0)/\Theta_x(x,w)$, the sky numerator and impact Jacobian are evaluated over the entire $|x-x_0|\le2w$, $0\le w\le10^{-74}$ tube. The code sums lower and upper rectangular integrals on $0\le z\le4$ after factoring out $e^{-n\gamma_e}$. It compares the ideal finite varying coefficients on this interval to the frozen-edge Gaussian integral $G_{\rm fe}$. The remaining near interval $4<z<64$ is charged by a positive upper, with the same bin bounds. Thus the Laplace contribution is bounded by actual finite integrals rather than an uncomputed $o(1)$. The computed cutoff $x_e+64^2\ell_e$ lies strictly between 0.09 and 0.0999.

For the far region $x\ge0.09$, use the global width cap and divide $[0.09,3]$ into intervals of length $0.001$. The reference polynomial is $y^4+4r_c y^3+c_2 y^2+w c_1 y+w c_0$. The Arb inequalities give $c_0<0$, $c_2>0$ and $\mathcal R(r_c+\sqrt w/2)<0$. The accessible outer turn thus satisfies $y>\sqrt w/2$. Its positive quotient after $y=y_t+v^2$ has constant at least $A_\ell\sqrt w$ and quadratic part at least $B_\ell v^2$, with $A_\ell=(c_2+c_1\sqrt w)_{\rm lower}>0$ and $B_\ell=(c_2)_{\rm lower}>0$. Consequently on each far cell

$$
\sqrt{B_\ell}\Lambda\le -\log w+C_f,\qquad
C_f=2\sum_{R_j=10,30}\log\!\left(1+2\sqrt{\frac{(R_j-1)B_\ell}{A_\ell}}\right).
$$

This is the explicit integrated quadratic upper, using $w\le1$. Since $N\ge n-1$, it proves $w\le \exp[C_f-\sqrt{B_\ell}T_{\rm lower}(n-1)]$. The maximum of these outward widths gives a full far solid-angle upper by the [Stage 7 strip bound](../stage7/全壳屏幕极限与尾部控制.md#2-不要求可见边缘横截的全局面积估计). The near and far estimates overlap harmlessly in the upper bound, and the lower bound uses only the positive near core. This covers the whole selected shell. The window is split into 32 outward $\tau$ cells and the hull of their **ratios** is taken. No extrapolation to another spin is made. [Arb implementation](certificate.py) · [Machine-readable budgets](results/finite_certificate.json)

The same positive sum gives two finite screen probabilities. The sign-specific clock brackets apply with the same $M_\pm$ multipliers. In the near core the positive sign has central bin fraction $e^{\gamma_0 d_0}/(e^{\gamma_0 d_0}+e^{\gamma_0(1-d_0)})$ at each label. The actual unsigned scaled slope on a cell is enclosed by

$$
\frac{|\beta|}{B_e}=z\sqrt{\frac{\mathcal R_{o,e}}{\mathcal R_o(x,w)}\,
       \frac{[\Theta_i(x_0,0)-\Theta_i(x_e,0)]/(x_0-x_e)}{\Theta'_e}}.
$$

For the probability of $|\beta|/B_e\le1$, charge a cell at full weight if its upper endpoint is at most one, at zero if its lower endpoint exceeds one, and at full upper weight only for an unresolved crossing. Uncomputed tails contribute only to the upper endpoints of both probabilities. Dividing the resulting positive bounds by the full area interval yields the finite probability certificates in the [results summary](numerical_results.md).
