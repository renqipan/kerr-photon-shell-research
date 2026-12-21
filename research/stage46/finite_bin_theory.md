# Finite polar orders and the onset of the return-time distribution

## Setting and statements

Use the [paper's exact event and sky measure](../../manuscript/main.tex), including both signs, the two fixed endpoints $R_s=10,R_o=30$, a ZAMO sky, and the exterior-return band. There is no source cut or extra weight. All probabilities below condition on precisely $n$ polar turns. Use dimensionless Boyer–Lindquist time. We rely on the physical support, uniqueness and tail estimates of [Appendices A and C](../../manuscript/appendices.tex), also developed in [Stage 37](../stage37/negative_matching.md). The following results refine the weak limit in Eq. (38).

Let $b=\kappa^{1/3}$, $s=nb$, $L=g^{-1}(-c_i\nu)$, $g(L)=8L-4/L^2$, $i=i_*+b^2\nu$ and $\tau_{\rm edge}=b^2 L^{3/2}$. **Assume $s$ and $\tau_{\rm edge}$ range in fixed compact subsets of $(0,\infty)$ as $n\to\infty$.** In particular the proof does not take $\tau_{\rm edge}$ to zero. Let $X=x_e$ be the exact spherical edge displacement in units of $M$, and $h=\sqrt X$. In this note $h$ and $X$ are local notation, distinct from the functions of the radial label in Sec. III. Write $\gamma(x)$ and $\tau(x)$ for spherical instability and time per polar half-period. A subscript $e$ denotes evaluation at $X$. Set

$$
\ell_e=\frac{1}{n\gamma'_e},\qquad
\delta=\ell_e/X,\qquad
B_t=-X^{3/2}\tau'_e/\gamma'_e,\qquad
A= X^{3/2}\tau_e/B_t,\qquad
Y=\frac{D_t-I_e}{B_t},\quad D_t=X^{3/2}(n\tau_e-\mathsf t).
$$

Use the exact finite spherical intercept $I_e$ in Eq. (39). Let $F_n$ be the CDF of $Y$. Since $B_t>0$, larger $Y$ means earlier arrival. The [normalized time law](launch_correction.md#a-positive-probability-law-for-use-at-finite-order) converts the deficit CDF to the usual arrival-time CDF. Introduce the two functions, taken as zero for $r\le0$,

$$
G(r)=\operatorname{erf}\sqrt r,\qquad
C(r)=e^{-r}\sqrt{r/\pi}\left(\frac18+\frac{3r}{4}\right).
$$

Define $u=j_\sigma-1+\eta$, so $-1<u<0$ on the minus sign and $0<u<1$ on the plus sign, up to zero-area endpoints. This is the fold value of $\Lambda/T-n$. The physical count has a small launch correction below. Use

$$
p_e(u)=\frac{\gamma_e e^{-\gamma_e u}}{2\sinh\gamma_e},\qquad -1<u<1 .
$$

Let $P_*(u)$ be the period-one primitive of the limiting polar time integrand with its mean removed, measured from the northern turn and normalized by $P_*(0)=0$. More precisely, if $a_t(v)$ denotes the angular part of $\mathrm d\mathsf t/\mathrm d\lambda$ at phase $1/2+v$ at the limiting impacts, then

$$
P_*(u)=T_*\left[\int_0^u a_t(v)\,\mathrm dv-u\int_0^1 a_t(v)\,\mathrm dv\right].
$$

**Theorem 1 (uniform CDF expansion).** Uniformly in real $y$, with $r=y+Au$,

$$
\begin{aligned}
F_n(y)&=\int_{-1}^{1}p_e(u)G(r)\,\mathrm du+O(h^2),\\
&=\int_{-1}^{1}p_e(u)\big[G(r)+\delta C(r)\big]\,\mathrm du+O(h^{5/2}),\\
&=\int_{-1}^{1}p_e(u)\left[G\!\left(r+\frac{h^3}{B_t}P_*(u)\right)
      +\delta C\!\left(r+\frac{h^3}{B_t}P_*(u)\right)\right]\,\mathrm du+O(h^3).
\end{aligned}
$$

[Theorem 3](launch_correction.md) retains the launch displacement and the coupling of the radial coordinate to the bin, improving the uniform remainder to $O(h^4)$. These are asymptotic error estimates, without fitted constants or a finite-$n$ numerical error certificate. The successive corrections account for the finite polar bin, the radial variation of both area and lapse, and the incomplete angular traversal. A correction to a CDF need not by itself be a probability measure in an exponentially remote tail.

**Theorem 2 (moving onset).** Write

$$
\Phi(v)=\frac{2}{3\sqrt\pi}
\left[(v+1)_+^{3/2}-(v-1)_+^{3/2}\right].
$$

Uniformly for $v$ on any compact interval,

$$
\frac{F_n(Av)}{\sqrt A}
=\Phi(v)-\frac{1}{\sqrt\pi}\int_{-1}^1
\left[\gamma_e u\,(v+u)_+^{1/2}
       +\frac{A}{3}(v+u)_+^{3/2}\right]\,\mathrm du+O(h^2).
$$

In particular,

$$
\Pr(D_t\le I_e)=\frac{2}{3}\sqrt{A/\pi}
\left[1-\frac{3\gamma_e+A}{5}+O(h^2)\right]
=\frac{2}{3}\sqrt{T_*/\pi}\left(\frac{s\tau_{\rm edge}}n\right)^{1/6}
\left[1-\frac75 T_*\left(\frac{s\tau_{\rm edge}}n\right)^{1/3}
+O(n^{-2/3})\right].
$$

The limiting intercept $8$ gives a different coefficient. The same radial endpoint constant $B_R$ as in the area correction of Eq. (50) enters here,

$$
B_R=\frac{1}{2T_*}\sum_{R=10,30}\sqrt{1+\frac4{R-1}},\qquad
\Pr(D_t\le8)=\sqrt A\,\Phi(B_R)+O(h^{3/2}).
$$

**Corollary (distance to the limiting CDF).** For $d_K$ the supremum over all real thresholds of the absolute CDF difference, and $Z$ of law $G$,

$$
d_K(Y,Z)=\sqrt A\,\Phi(0)+O(h^{3/2}),\qquad
d_K((D_t-8)/4,Z)=\sqrt A\,\Phi(B_R)+O(h^{3/2}).
$$

The onset result alone would give just a lower bound. The upper bound requires the uniform control in Theorem 1. These results apply to a geometric time deficit. They do not give an arrival-flux distribution or an individual ray's latest possible arrival.

## Proof

### 1. Scales and the exact order chart

Since $b^2L=(s\tau_{\rm edge}/n)^{2/3}$, Eqs. (28)–(29) yield $X=b^2L[1+O(b^2L)]$, $n h^3\asymp1$ and $\kappa^2=O(X^9)$. Here and below, comparisons are uniform on the specified parameter sets. The spherical impact formulae, the regular polar amplitude substitution and the identity $P_c(r_c)/\Delta_c=2r_c/x$ give on $X\le x\le2X$

$$
\gamma(x)=2T_*\sqrt x\,[1+O(x)],\qquad
\tau(x)=4T_*/x+O(1).
$$

These remainders retain their stated orders through three $x\partial_x$ derivatives at fixed spin. Indeed $q_c-3=O(x)$, $\ell_c-2=O(x^2)$ and $\kappa^2/x^3=O(x^6)$ with the same derivative property, and the two complete polar integrals are smooth at the limiting impacts. Thus $B_t=4+O(h^2)$, $A=T_*h[1+O(h^2)]$, $\gamma_e=2T_*h[1+O(h^2)]$, and $\delta\sim1/(nT_*h)\asymp h^2$.

Use the spherical label $x=x_0$ defined by the actual observer potential $\Theta_i=\Theta_i(x,0)$, and let $z=(x-X)/\ell_e$. The physical anchor differs from $x$ by $O(w)$. The relative near-tail bound of Appendix C is a polynomial times $t^{-1/2}e^{-ct}$ in $t=n(\sqrt{x}-\sqrt X)$. At $z=K\log(1/h)$ this $t$ is comparable to $z$, and it increases thereafter. Choosing $K$ sufficiently large makes the normalized omitted mass $O(h^N)$ for any prescribed finite $N$, including the far sheet of Appendix A. Fix $N>6$ throughout. A notation $P(z)$ below allows a fixed polynomial in $1+z$, which can change from line to line. On the retained interval $x=X(1+\delta z)$.

We need more precision than a qualitative logarithmic equivalent. On this interval the uniform bound $w\lesssim x^2 e^{-n\gamma(x)}$ following Eq. (C4) and the root comparison imply $p=(r_t-r_c)/x_{\rm phys}=O(e^{-c/h^2})$. Here $x_{\rm phys}=r_c-1$ is the physical anchor, whereas $x=x_0$ is the spherical fold label. The uniform bound is needed because the retained interval grows in units of $\ell_e$. The estimates behind Eq. (C3) give, to errors smaller than every power of $h$,

$$
w=\mathcal A(x)e^{-\gamma(x)(n+u-\sigma d(x))}[1+O(h^N)],\qquad
\left|\partial_\eta w\right|=\gamma(x)w[1+O(h^N)].
$$

Here $\mathcal A$ is the intercept of Eq. (C2), $d(x)$ the spherical observer phase offset in Sec. II. The exact phase relation is $\Lambda/T=n+u-\sigma d(x)+O(w)$ at fixed fold label. In particular $d=O(\sqrt{x-X})=O(h^2\sqrt z)$, without a singular $w$ derivative at $z=0$.

For clarity, the quantitative upgrade follows by splitting the scaled radial integral at displacement $\sqrt p$. The inner quadratic comparison gives error $O(\sqrt p(1+|\log p|))$ and the outer spherical replacement has relative error $O(p)$ there or smaller. For the log-width derivative, the normalized constant-coefficient term in the regularized quotient has weight proportional to $(1+t^2)^{-3/2}$ after the rescaling in [Stage 37](../stage37/negative_matching.md). For $t\le p^{-1/4}$ the relative contribution of the higher powers of the quotient is $O(\sqrt p)$, while the integrated majorant beyond that point is $O(\sqrt p)$. The derivatives of the other coefficients and finite endpoints cost $O(p(1+|\log p|))$. The fixed-fold drift costs $O((w/x)(1+|\log p|))$. These are all smaller than every power of $h$, even after multiplication by any fixed powers of $n$ and $1/X$. This argument uses the exponentially narrow event widths, not just convergence of the phase slope.

### 2. Area to first radial order

The density of Eq. (C4) becomes, up to a constant and a relative $O(h^N)$, the product

$$
\frac{(S_oB_o)(x,0)\,\ell_e}{\sqrt{\Theta_i(x,0)}}\,
\mathcal A(x)\gamma(x)e^{-n\gamma(x)}e^{-\gamma(x)(u-\sigma d(x))}.
$$

The factor $S_o B_o$ is regular here with bounded $x$ derivative, and $\Theta_i(x,0)=\Theta'_e\ell_e z[1+O(\ell_e z)]$ with $\Theta'_e\to8$. From Eq. (C2), $\mathcal A(x)=64x^2[1+O(\sqrt x)]$ with the same relative remainder under $x\partial_x$. The ratios of $\mathcal A(x)$ and $\gamma(x)$ to their edge values thus supply $1+(5/2)\delta z+O(h^3P(z))$ together. Also

$$
n(\gamma(x)-\gamma_e)=z-\delta z^2/4+O(h^4 P(z)).
$$

The launch offset and the variation of $\gamma$ multiplying $u$ cost $O(h^3P(z))$ in the exponent. Dividing by the total mass therefore gives density in $\mathrm dz\,\mathrm du$

$$
g_0(z)p_e(u)\,[1+\delta a(z)+O(h^3P(z))],\qquad
g_0(z)=\frac{e^{-z}}{\sqrt{\pi z}},\qquad
a(z)=\frac52z+\frac14z^2-\frac{23}{16}.
$$

The normalization uses $\mathbb E Z=1/2$, $\mathbb E Z^2=3/4$. The error integrates absolutely to $O(h^3)$ after extending the approximating densities beyond the retained interval. In particular, the sign weights are already included in $p_e$.

### 3. Two radial legs and the endpoint constant

Let $I(x)$ be Eq. (39) evaluated at spherical label $x$, including the prefactor $x^{3/2}$. Then

$$
I(x)=8-2\sqrt x\sum_{R=10,30}\sqrt{1+4/(R-1)}+O(x),
\qquad x I'(x)=-\sqrt x\sum_{R=10,30}\sqrt{1+4/(R-1)}+O(x).
$$

To see the endpoint contribution, put $v=(r-1)/x$, $1\le v\le(R-1)/x$. In the integrand, the numerator $x[K_t^c(r_c)-K_t^c(r)]$ is $4(1-1/v)+O(x(1-1/v))$. At extremality this follows by subtracting the values at $1$ and $v$ of

$$
xK_t^c(1+xv)=4/v+x(6+2/v^2)+x^2(4v+2/v)+x^3(v^2+1).
$$

For finite spin replace $2xv+x^2(v^2+1)$ in the unscaled $P$ by $2xv+x^2(v^2+1)-2\kappa^2(1+1/x)$, and $x^2v^2$ in $\Delta$ by $x^2v^2-\kappa^2$. The resulting scaled correction is $O(\kappa^2/x^2)$ with a bounded $v$ derivative of the same order near $1$, so the same subtraction estimate holds. The denominator after removing $v-1$ is

$$
\sqrt{4(1+x)(v+\kappa^2/x^3)+x(v-1)^2}
=\sqrt{v(4+xv)}[1+O(x)].
$$

The relative errors are still $O(x)$ after one log derivative at fixed $v$ and spin, by the same rational expressions and $xv\le R-1$. The remaining integral per leg is

$$
\int_1^{(R-1)/x}\frac{4\,\mathrm dv}{v^{3/2}\sqrt{4+xv}}
=2\sqrt{4+x}-2\sqrt{x}\sqrt{1+4/(R-1)} .
$$

The leading integrand is integrable uniformly, its log derivative is bounded by a constant times itself, and the moving endpoint term in the differentiated error is $O(x^{3/2})$. This proves the derivative estimate as well. In particular $I_e=8-4T_* B_R h+O(h^2)$.

A sharper endpoint formula also fixes the first relative correction at $D_t=8$. Write $a_R=R-1$, $W=\sqrt{4v+x(v+1)^2}$ and $K=K_t^c(1+xv)$. For the extremal terms of the integrand, direct differentiation gives

$$
\frac{x[K_t^c(r_c)-K]}{(v-1)W}
=\partial_v\left(-\frac{2W}{v}-x^2W\right)+\frac{2x^2(1/v-1)}{W}.
$$

At nonzero spin the scaled numerator error above and the relative denominator error $O(\kappa^2/x^3)$ against $W$ give integrated error $O(x^6)$ on this path. Evaluating the primitive at $1$ and $a_R/x$, and using $t=xv$ for the remaining integral, gives

$$
\begin{aligned}
I(x)&=8-4T_*B_R\sqrt x+4x-C_R x^{3/2}+O(x^2),\\
C_R&=\sum_{R=10,30}\left[
\frac{2}{\sqrt{a_R(4+a_R)}}+\sqrt{a_R(4+a_R)}
 +4\operatorname{asinh}(\sqrt{a_R}/2)\right].
\end{aligned}
$$

Indeed the residual containing $1/v$ is $O(x^2)$ and the other one is $-2x^{3/2}\int_x^{a_R}[4t+(t+x)^2]^{-1/2}\mathrm dt$. Replacing the lower endpoint by zero and $t+x$ by $t$ costs $O(\sqrt x)$ inside the integral, since the relative denominator error is $O(x)$ for $t\ge x$. This yields the stated inverse hyperbolic sine.

### 4. Time along the physical bin

Subtract the spherical radial kernel before integrating the excursion. The residual in [Stage 40](../stage40/edge_lapses.md) can be replaced by the spherical zero-width integral up to $O(h^N)$ on the retained chart. Indeed the interval from the turn to scaled displacement $\sqrt p$ costs $O(\sqrt p)$ by the root-factor majorant, and beyond it the relative denominator error is $O(p)$. The impact correction costs $O(nw/\sqrt x)$ in scaled time. All costs from the $O(w)$ reanchoring have at most polynomial prefactors in $1/h$.

The exact angular primitive is a linear term plus a period-one term $P_x$ measured from the turn. The terminal phase differs from the northern-turn origin by $u$ modulo one, while the initial phase differs by $\sigma d(x)$. Smooth dependence gives $P_x(u)=P_*(u)+O(X)$ uniformly and $P_x(\sigma d)=O(d)$. Consequently, up to $O(h^N)$ with the finite spherical primitive retained,

$$
D_t=h^3 n(\tau_e-\tau(x))+(X/x)^{3/2} I(x)
-h^3\left[(u-\sigma d)\tau(x)+P_x(u)-P_x(\sigma d)\right].
$$

Taylor expansion of the first term divided by $B_t$ gives $z-\delta z^2+O(h^4P(z)z)$ since $X\tau''_e/\tau'_e=-2+O(X)$. The centered second term divided by $B_t$ gives $-3\delta z+O(h^3 z P(z))$ by Step 3. It follows that

$$
Y=z+\delta b_1(z)-Au-\frac{h^3}{B_t}P_*(u)+R,\qquad
b_1(z)=-z^2-3z,\qquad
|R|\le C[h^3(\sqrt z+z)P(z)+h^5].
$$

The $\sqrt z$ term includes the launch correction. Its vanishing at the fold matters to the uniform error estimate.

### 5. Pushforward and uniform control of threshold errors

On the retained chart put $q=z+\delta b_1(z)$. This change is increasing and $q/z=1+O(\delta(1+z))$. The transported radial density is

$$
g_0(q)\left[1+\delta\left(a(q)-b_1'(q)-b_1(q)\frac{g_0'(q)}{g_0(q)}\right)\right]
=g_0(q)\left[1+\delta\left(\frac1{16}+q-\frac34 q^2\right)\right]
$$

up to integrable error $O(h^3)$. Indeed $b_1(0)=0$ and the Taylor remainder in the smooth ratio of densities is bounded by $O(\delta^2 P(q))$ even as $q\downarrow0$, using the relative change $q/z$. The first-order correction integrates from zero to $C(r)$ since $C'(q)=g_0(q)(1/16+q-3q^2/4)$. The chart cutoff can again be dropped at negligible cost.

To bound the effect of $R$ on a threshold, hold $u$ fixed and write $r=y+Au+h^3P_*(u)/B_t$. A changed decision requires $|q-r|\le C[h^3(\sqrt q+q)P(q)+h^5]$. For $0\le q\le1$, putting $t=\sqrt q$ gives $|t-\sqrt{r_+}|\le C'(h^3+h^{5/2})$. More precisely, either $|q-r|\le C' h^3\sqrt q$ or $|q-r|\le C'h^5$. The first set has probability $O(h^3)$ after the square-root substitution. The second set has probability $O(h^5/\sqrt A)$ after integrating over $u$, because $u\mapsto Au+h^3 P_*(u)/B_t$ has derivative comparable to $A$ and range $O(A)$. Convolution with $g_0$ then has density bounded by $C/\sqrt A$. On unit intervals $j\le q\le j+1$, $j\ge1$, the affected length is at most $O(h^3 P(j+1))$ and the majorant decays exponentially. This proves the third line of Theorem 1. Dropping the bounded primitive moves thresholds by $O(h^3)$ at density $O(1/\sqrt A)$, hence costs $O(h^{5/2})$. Dropping $\delta C$ costs $O(h^2)$ globally and just $O(h^{5/2})$ for bounded $y/A$.

### 6. Onset and the two Kolmogorov constants

On the moving scale $y=Av$, expand $p_e=(1-\gamma_e u)/2+O(h^2)$ and $G(r)=2\sqrt{r_+/\pi}(1-r_+/3+O(r_+^2))$. Step 5 gives Theorem 2. At zero the ratio of the integrals of $u^{3/2}$ and $u^{1/2}$ on $[0,1]$ is $3/5$. Since $(8-I_e)/(B_t A)=B_R+O(h)$, the second onset follows by local Lipschitz continuity of $\Phi$.

In particular $v_8=(8-I_e)/(B_t A)=B_R-h/T_*+O(h^2)$. As $0<B_R<1$ for these two radii, $\Phi$ is smooth near $B_R$. The first relative correction at the limiting intercept can therefore also be evaluated without $I_e$,

$$
\frac{\Pr(D_t\le8)}{\sqrt A}
=\Phi(B_R)-\frac{h}{T_*}\Phi'(B_R)
 -\frac{1}{\sqrt\pi}\int_{-1}^1\left[
 \gamma_e u (B_R+u)_+^{1/2}
 +\frac{A}{3}(B_R+u)_+^{3/2}\right]\mathrm du+O(h^2).
$$

For every $d\ge0$, $0\le G(y+d)-G(y)\le G(d)\le2\sqrt{d/\pi}$ by monotonicity and the decreasing density on the positive axis. Apply this to both signs of the random shift $A(u+c)$ for $c=0$ or $B_R$. The positive and negative contributions are separately bounded by $\sqrt A\,\Phi(c)$ and $\sqrt A\,\Phi(-c)$ up to $O(h^{3/2})$ from the tilt. The larger one is the positive bound. For the second normalization compare first with $G((4/B_t)y)$. The additional scale factor $4/B_t=1+O(h^2)$ changes the unshifted CDF uniformly by $O(h^2)$ since $r g_0(r)$ is bounded. The shift error $O(h^2)$ in the threshold costs $O(h^{3/2})$ by the convolution bound above. The threshold zero attains the leading bound in both cases.

## Scope and reproducibility

The estimates are asymptotic and conditional on the exact-order geometry of the paper. They cover fixed positive windows of $s$ and $\tau_{\rm edge}$, not all joint paths in Eq. (24). They use no extrapolation in observer distance, disk transmission or source variability. The [CDF code](corrected_cdf.py) evaluates the angular primitive via the positive elliptic parameter $m=(2\sqrt3-3)/(4\sqrt3)$ and $P_*(u)=\sqrt{4\sqrt3}[E(\operatorname{am}(2Ku|m)|m)-2E(m)u]$, periodically reduced to $|u|\le1/2$. This follows by integrating $a_t=1+(2\sqrt3-3)\operatorname{cn}^2(2Ku|m)$ along the limiting polar orbit. The independent [phase-boundary calculation](validation/boundary.py) retains the finite spherical factors throughout the radial integration.
