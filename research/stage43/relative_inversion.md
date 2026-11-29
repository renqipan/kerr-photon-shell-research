# Relative turning-root and event-slope estimates

Take the reference outward tube with $q_c\geq0$ and $0<w\leq0.01$. Let $v=\log(w/b^4)$ on each fixed-$b$ problem, and put $\delta=e^v$. The derivative in $v$ is identical to the derivative in $\log w$. All limits here keep $s=nb$ in a compact positive interval. For the first endpoint correction the critical range is $1\leq s\leq6$, $|\nu|\leq1$. Ordinary observers range over compact subsets of $(i_*,\pi/2]$. [Physical support](../stage30/physical_band.md) · [Endpoint correction](../stage34/first_correction.md)

## Relative comparison on a growing radial core

Let $R^{-1}\leq X\leq R^2$ and let $D$ bound the trial widths $\delta$, including the inverse widths at a compact interval of clock levels slightly larger than the interval of $s$. The necessary-width bound also places all physical bins below a fixed such $D$. The model turning displacement $p=Y_t-X$ satisfies

$$
p^2(p+H)=\delta(p+X),\qquad 0<p\leq \sqrt{D},\qquad H=X+X^{-2}.
$$

For $t=(r-r_c)/b^2$ write the exact $b^{-6}\mathcal R/4$ as $U_b(t)-\delta V_b(t,v)$. With $r_c=1+b^2X$, $x=b^2X$ and $E(x)=1+(x^3-7x^2)/4+b^6$, the exact expressions are

$$
\begin{aligned}
U_b(t)&=r_c t^2(t+H)+b^2t^4/4,\\
V_b(t,v)&=r_c^{3/2}X(1-b^2/X^2)+r_c^{3/2}(2+x)t/2\\
 &\quad+\frac{b^2\sqrt{r_c}(x+4)}4 t^2-\frac{b^2\delta E(x)}4
       +\frac{b^6 X\delta}2t+\frac{b^6\delta}4t^2 .
\end{aligned}
$$

On $0<t\leq 2\sqrt{D}$, define $\epsilon_U=U_b/[t^2(t+H)]-1$ and $\epsilon_V=V_b/(t+X)-1$. Both, and the first two derivatives needed in $\log t,v,\log X$, are bounded by $Cb^2P(R)$ for a fixed polynomial $P$. The factors $t+X$, $t+H$ and $X$ have reciprocal bounds polynomial in $R$, while $\delta$ is bounded above. This comparison divides by $t^2$ only where it is a common factor. It therefore holds down to arbitrarily small $t$ and $\delta$.

The logarithmic derivative $\partial_{\log t}\log[t^2(t+H)/(t+X)]$ lies in $[1,3]$. For $Cb^2P(R)$ small, logarithmic brackets on either side of $p$ locate the exact outer root $p_b$, which is simple by the positive-root comparison. The bracket and its derivatives give

$$
|\log(p_b/p)|+|\partial_v\log p_b-\partial_v\log p|\leq Cb^2P(R).
$$

Indeed the root equation for $\log p_b$ differs from the model one by $\log(1+\epsilon_U)-\log(1+\epsilon_V)$. Its slope is bounded below and the differentiated equation has right-hand side $1+O(b^2P(R))$. The same estimates give the logarithmic $X$ derivative bounds used in the fold composition.

After $t=p_b+u^2$ the scaled quotient is $Q_b=A_b+B_bu^2+C_bu^4+b^2u^6$. For $Q_0=A+Bu^2+4u^4$, $A=4(3p^2+2Hp-\delta)$, $B=4H+12p$, use $\delta\leq p(p+H)$ and $A\geq4p(p+H)$. The errors in the constant coefficient and its $v$ derivative are bounded by $Cb^2P(R)A$. This follows by replacing $p_b$ and its logarithmic derivative in $A_b=4\partial_t(U_b-\delta V_b)|_{p_b}$. Width terms stay proportional to $\delta$ and the other derivatives carry a factor $p_b$ or a higher power. The analogous bounds for $B,C=4$ hold on their own scales. In particular an estimate of order $b^2$ on the unregularized potential alone would be insufficient.

## Both event charts and the two endpoints

At fixed $X$ the quotient comparison is direct. For a fixed observer fold coordinate $Z=\sqrt{\Theta_i}/b$, solve $\Theta_i(x,w)=b^2 Z^2$ on the transverse near branch. At $w=0$ the leading label $X_0$ solves $g(X_0)+c_i\nu=Z^2$. The expansion of the observer potential and the positive guard $\Theta_x\gtrsim H/X$ give $\log(X/X_0)=O(b^2P(R))$. Implicit differentiation gives $\partial_v x=-w\Theta_w/\Theta_x$ and $\partial_v\log X=O(b^2\delta P(R))$. The coefficient estimates and their derivatives compose with this difference. The complementary observer phase is regular at fixed $Z$ and its $v$ derivative is $O(wP(R))$. For ordinary observers the initial phase is differentiable at fixed $X$ with the same small width derivative.

Compare $Q_b$ to $Q_0+b^2u^6$. The value and $v$ derivative differences of the inverse square roots are bounded by $Cb^2P(R)(Q_0+b^2u^6)^{-1/2}$. Its integral is bounded on the trial clock levels. For the remaining sextic difference $D_b(Q_0)=(Q_0+b^2u^6)^{-1/2}-Q_0^{-1/2}$, the derivative with respect to $v$ is bounded by $Cb^2u^2/\sqrt{Q_0}$ on $u\leq1$, and by $Cb^2P(R)(1+u^2)/u^4$ on $u\geq1$. The first expression is bounded at zero since $Q_0\geq4u^4$. Both bounds are integrable on their intervals. For the value comparison subtract $D_b(4u^4)$, which is independent of $v$. On each leg, the pure quartic difference plus the missing limit tail equals $-\sqrt{4+b^2U_j^2}/(2U_j)$ with $U_j=\sqrt{R_j-r_t}/b$. This gives the $-bB_R$ clock shift. Motion of $U_j$ costs $O(b^3P(R))$ after differentiation because $\partial_v U_j=O(bP(R))$ and the integrand there is $O(b^2)$. The period change and the observer phase derivative produce $O(b^2P(R))$ errors in the scaled event slope. Thus, on both charts,

$$
b\Lambda/T=J_0-bB_R+O(b^2P(R)),\qquad
b\partial_v\mathcal E=\partial_v J_0+O(b^2P(R)).
$$

In the fold formula the model clock uses $X_0$. A model inverse at levels strictly above and below the required interval brackets every $\eta\in[0,1]$ for small $b$. The graphs of the trial widths are connected in both charts. The regularized coefficient estimates of the physical polynomial give the strict decreasing slope $-\partial_v\mathcal E\gtrsim h^{-1/2}$ there, including all admitted near widths. The positive logarithmic width envelope and inverse-slope bound then control the coarea measure.

On the regular chart the normalized ordinary density is bounded by $(H/X)\sqrt H\,\delta_{\widetilde s}(X)$ in $dX\,d\eta$. On the near fold chart the bound is $\sqrt H\,\delta_{\widetilde s}(X)$ in $dZ\,d\eta$. The fold cuts off small $X$ when $\nu$ is bounded. The model tail is polynomial times $\exp[-c(\sqrt X+1/X)]$. Thus a core with $R$ proportional to $1+|\log b|$ leaves an $O(b^2)$ mass after division by $b^7$ in the ordinary family or $b^6$ in the critical family. When normalizing the positive overlap by $b^7/\sqrt{\Theta_*(i)}$, the narrow small-$X$ fold is charged separately by the exponential small-$X$ envelope. The complement with $h$ bounded away from zero is exponentially small in $1/b$ by the necessary width and a positive sky-area bound. Summing both complete bins cancels the first-order observer phase shifts in the core. These estimates justify applying the endpoint shift to the full physical measure.

## The moving subcritical chart

Let $L\to\infty$, $u_e=b^2L\to0$ and fix a sufficiently small $r_0>0$. The necessary width excludes visible $x<u_e/2$. On $u_e/2\leq x\leq r_0$ we have $\kappa^2/x^3=O(L^{-3})$, $\Theta_x\gtrsim1$ and $\Theta_w=O(1)$. The fixed-fold chart $\Theta_i(x,w)=\Theta_i(x_0,0)$ has $|x-x_0|=O(w)$ and $x_v=O(w)$. The finite intercept $A_\kappa(x)$ uses both exact endpoints. Logarithmic trial levels $\log(A_\kappa(x_0)/w)=n\gamma_\kappa(x_0)\pm1$ bracket the whole bin on this chart. The period and phase are bounded on it, the clock satisfies the matched two-leg estimate, and $\gamma_\kappa\partial_v\mathcal E|_{\Theta_i}=-1+o(1)$ there. This yields the single near root for every complete phase interval. [Detailed logarithmic estimates](../stage37/negative_matching.md)

The normalized density is dominated in $t=n(\sqrt{x_0}-\sqrt{x_e})$ by $C(1+t)^6t^{-1/2}e^{-ct}$ after division by $x_e^{11/4}n^{-1/2}e^{-n\gamma_e}$. This follows from $w\lesssim x_0^2e^{-n\gamma_\kappa(x_0)}$, the inverse event slope proportional to $\sqrt{x_0}$, the square-root visibility factor, and $\gamma_\kappa(x_0)-\gamma_e\gtrsim\sqrt{x_0}-\sqrt{x_e}$. The far area is $O(e^{-c_0/b})$, hence negligible relative to that scale. For an equatorial strip of width $O(x_e)$, changing the bin phase to the terminal latitude multiplies the near envelope by $O(x_e)$. The far area is also negligible relative to $x_e$ times the edge scale. This justifies letting the compact radial interval grow in the strip proof. The signed gap expansion is uniform on compact concentration intervals before this final integration. [Finite outward budget](../stage39/finite_error.md) · [Thin-strip limit](../stage42/coherence.md)
