# The first full-shell correction to the exact-order area

Keep $R_s=10$, $R_o=30$, and the reference normal band $0<w\le0.01$. Write $b=\kappa^{1/3}$ and use the actual integer-scaled order $s=nb$. In the critical family $i=i_*+b^2\nu$, $|\nu|\le1$, $1\le s\le6$, let $\mathcal C(s)=C(s,\nu)$ and $m=6$. At fixed ordinary inclinations in a compact subset of $(i_*,\pi/2]$, with $s$ in a compact positive interval, let $\mathcal C(s)$ be the ordinary coefficient of [Stage 31](../stage31/crossover_theory.md#ordinary-single-order-full-shell) and $m=7$. Then, for some finite $N$,

$$
\begin{aligned}
\frac{G_{\kappa,n}}{b^m}
&=\mathcal C(s+bB_R)+O\!\left(b^2[1+|\log b|]^N\right)\\
&=\mathcal C(s)+bB_R\mathcal C'(s)+o(b),\\
B_R&=\frac{1}{2T_*}\sum_{j=s,o}\sqrt{1+\frac{4}{R_j-1}} .
\end{aligned}
$$

The finite-endpoint clock intercept $B_R>0$ is already present in the [Stage 6 cumulative result](../stage6/全域显式常数与有限参数误差.md). It survives exact-order coarea. The initial observer phase and event-bin offsets cancel at first order after summing the signs and integrating one complete bin. The strictly negative derivative $\mathcal C'(s)$ makes the first correction nonzero throughout the stated families. The remainder excludes a term $b\log b$ and permits higher-order logarithms. It supplies no practical-spin error constant.

## Clock value and slope on a growing window

Take $R$ large and $1/R\le X\le R^2$, where $X=(r_c-1)/b^2$. Use $v=\log\delta$ with $\delta=w/b^4$. Restrict trial model clocks to a compact positive interval including the exact event levels. The Stage 23 common-window proof for the critical family and the Stage 31 width bound for the ordinary family put the required widths below a fixed $D$. In this window $H=X+X^{-2}=O(R^2)$ and the model displacement $p\le\sqrt D$. The regularized model quartic is $Q_0=A+Bu^2+4u^4$ with positive coefficients and $A,B=O(R^2)$. The exact quartic with scaled sextic term is $Q_b=A_b+B_bu^2+C_bu^4+b^2u^6$. By the positive relative coefficient comparisons from [Stages 6 and 22](../stage22/quantitative_progress.md), the difference between the exact scaled integrand and the integrand with $Q_0+b^2u^6$ has integral $O(b^2P(R))$, where $P$ is a polynomial. The relative comparison of $A_b/A$ covers arbitrarily small positive trial widths.

Let $U_j=(R_j-r_t)^{1/2}/b$ and set $D_b(Q)=(Q+b^2u^6)^{-1/2}-Q^{-1/2}$. Since $Q_0\ge4u^4$,

$$
|D_b(Q_0)-D_b(4u^4)|
\le C b^2\min\{1,(A+Bu^2)/u^4\}.
$$

The first bound follows by differentiating in the sextic term, and the second by also differentiating in the quartic perturbation. Its integral is $O(b^2P(R))$ by splitting at $u=1$. Replacing $Q_0$ by $4u^4$ above $U_j$ costs $O(P(R)U_j^{-3})$. The pure quartic difference, including the omitted leading tail, is exactly

$$
2\int_0^{U_j}D_b(4u^4)\,du-2\int_{U_j}^{\infty}(4u^4)^{-1/2}\,du
=-\frac{\sqrt{4+b^2U_j^2}}{2U_j}.
$$

Since $r_t-1=O(b^2P(R))$, this equals $-\tfrac b2\sqrt{1+4/(R_j-1)}+O(b^3P(R))$. Thus $b\Lambda/T=J_0-bB_R+O(b^2P(R))$, including the $O(b^2P(R))$ period change. The same-point width derivative is $J_{0,v}+O(b^2P(R))$ by the [Stage 26 derivative comparison](../stage26/phase_and_clock.md#a-first-derivative-clock-error-of-order-b2r). That argument interpolates the common-sextic forms and uses an integrable majorant for the derivative of the remaining sextic difference. At fixed $X$ the same proof uses the ordinary coefficient estimates in Stage 22 and has no drift terms. At fixed fold $Z$ the visibility inverse changes $\log X$ by $O(b^2P(R))$ from its limiting value, with $\partial_v\log X=O(b^2P(R))$. The limiting clock and its derivatives have polynomial bounds under this shift. For example the finitely many required log-derivatives of $Q_0$ divided by $Q_0$ are bounded by constants: the coefficients are positive rational expressions, $H=X+X^{-2}$, and $p(\delta)$ has bounded log-derivatives. Moving endpoints and the bounded polar phase give no order-$b$ width derivative. On each fixed compact core the matched difference divided by $b^2$ has a finite limit by the same majorant, so the compact clock also has no $b^2\log b$ term.

## Exact event inversion and screen coarea

In one sign the event is $\Lambda/T+q_\sigma=n+j_\sigma-1/2+t$, $0\le t\le1$, $j_-=0$, $j_+=1$. Let $q^0_\sigma$ be the limiting initial phase for the fixed ordinary inclination or the critical fold. Then $q_-^0+q_+^0=1$. On the critical fold $q_\sigma-q_\sigma^0=O(bP(R))$, while at a regular ordinary observer the error is $O(b^2P(R))$. At the exact root,

$$
J_0=s+b(B_R+j_\sigma-1/2+t-q_\sigma^0)+O(b^2P(R)).
$$

The scaled event-width derivative has the same-point model slope up to $O(b^2P(R))$. The model slope has a polynomial inverse on the trial clocks by the [Stage 23 moment lower bound](../stage23/closure_proof.md#1-a-common-domain-for-every-window-radius), which is independent of the observer. These estimates also give full-phase regular core roots in the ordinary chart by bracketing the trial widths. The positive exact coarea factor per sign is the limiting regular sky factor times $W_{s+b(B_R+j_\sigma-1/2+t-q_\sigma^0)}(X)$, up to $O(b^2P(R))$ in normalized units. Here $W_s=-\partial_s d_s$, with $J_0(X,d_s)=s$. In the critical chart the limiting regular factor is $2S_*$ in $dZ\,dt$. In the ordinary chart it is $S_*(i)g'(X)/\sqrt{\Theta_*(i)}$ in $dX\,dt$. The sky and impact factors differ from these by $O(b^2P(R))$ using the [exact Jacobians](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers). Log-derivative bounds and the slope lower bound justify Taylor expansion of $W$ with polynomial bounds on the window. In the sum over both signs,

$$
\sum_{\sigma}\int_0^1 (j_\sigma-1/2+t-q_\sigma^0)\,dt=0 .
$$

The correction follows from the single-order coarea calculation. It uses the exact width slope directly.

For the critical chart choose the common phase-independent fold core of [Stage 23](../stage23/closure_proof.md). The [Stage 24 physical and model tail bounds](../stage24/threshold_proof.md) have normalized size polynomial in $R$ times $e^{-cR/4}$, plus a far term exponentially small in $1/b$. The ordinary [Stage 31 tails](../stage31/crossover_theory.md#ordinary-single-order-full-shell) have the same type of estimate outside $[1/R,R^2]$: the model width envelope is polynomial in $X+X^{-1}$ times $\exp(-c[\sqrt X+X^{-1}])$, and the fixed-far part is exponentially small in $1/b$. Bounds for the $s$ derivative of the model also follow from the differentiated small-width expansion in Stage 31. Taking $R=C(1+|\log b|)$ with sufficiently large fixed $C$ makes all tail terms $O(b^2)$ and leaves the integrated core remainder $O(b^2[1+|\log b|]^N)$. The ordinary argument uses the regular-screen domain bounded away from the critical inclination.

## The sign of the area correction

At fixed $X$ put $D=H-X>0$. In terms of the model turning displacement $p$,

$$
\delta=p^2+\frac{Dp^2}{p+X},\qquad
A=8p^2+4(H+X)p+\frac{4DXp}{p+X},\qquad B=12p+4H .
$$

In particular $\delta_p,\delta_{pp}>0$. The model clock integral is strictly decreasing and strictly convex in $p$. The sign of the second derivative of $Q_0^{-1/2}$ is the sign of $3(Q_{0,p})^2-2Q_0Q_{0,pp}$. We have $Q_{0,pp}\le16$, $A_p\ge16p+4H$, and $A\le8p^2+8Hp$. Comparing coefficients in $u^2$ shows $3(A_p+12u^2)^2-32(A+B u^2+4u^4)>0$. The constant term is bounded below by $512p^2+128Hp+48H^2$, and the $u^2$ and $u^4$ coefficients are positive. Inverting $J_0(p)$ gives $(d_s)_{ss}=\delta_{pp}/J_{0,p}^2-\delta_p J_{0,pp}/J_{0,p}^3>0$. Hence $\partial_s W_s<0$ pointwise and $\mathcal C'(s)<0$ by positive screen weights and the differentiated tail bound.
