# WP2. Inclination crossover and common positive overlap

Use the Stage 30 finite ZAMO screen, $R_s=10$, $R_o=30$, the exterior returning branch in the common normal band $0<w\le w_0\le0.03$, and $s=nb$ with $b=\kappa^{1/3}$. All local-uniform statements about $s$ below are on a fixed compact $[s_0,s_1]\subset(0,\infty)$. Write $g(X)=8X-4/X^2$, $c_i=\Theta_*'(i_*)>0$, and $L(\nu)=g^{-1}(-c_i\nu)$. The fold coordinate is $Z=\sqrt{V_\nu(X)}$, so that $Z^2=V_\nu(X)=g(X)+c_i\nu$. The Kerr visibility threshold itself is established background. [Gralla–Lupsasca–Strominger, Eq. (3.48)](https://arxiv.org/html/1710.11112v2) · [Stage 30 event geometry](../stage30/normal_form.md)

## Coefficient, cumulative derivative, and regular quadrature

Put $H=X+X^{-2}$, $v=\log\delta$, and let $d_s(X)>0$ solve $J_0(X,d_s)=s$. The positive event weight is

$$
W_s(X)=\frac{d_s(X)}{-J_{0,v}(X,d_s(X))}=-\partial_s d_s(X).
$$

Let $S_*=S_o(1,2,3,i_*,\Theta_o=0)$ be the one-sign regular sky factor in Stage 30. In units of solid angle,

$$
\begin{aligned}
\Phi(s,\nu)&=2S_*\int_{L(\nu)}^\infty
 \frac{g'(X)d_s(X)}{\sqrt{g(X)-g(L(\nu))}}\,dX,\\
C(s,\nu)&=2S_*\int_{L(\nu)}^\infty
 \frac{g'(X)W_s(X)}{\sqrt{g(X)-g(L(\nu))}}\,dX
=4S_*\int_0^\infty W_s\!\left(g^{-1}(Z^2-c_i\nu)\right)dZ .
\end{aligned}
$$

The two signs multiply the one-sign measure by 2. The factor $g'(X)=8H/X$ is the limiting impact Jacobian. Exact event coarea supplies the positive $1/(-J_{0,v})$. The formula is the Stage 23/27 coefficient with $P_*=2S_*$. It also gives $C=-\partial_s\Phi$. This differentiation takes place in the limiting model with an integrable bound, independently of convergence of physical cumulative areas.

Here is a tail estimate that justifies differentiation and gives the negative-side constant. Let $p>0$ solve $\delta=p^2(p+H)/(p+X)$ and factor the regularized quartic in the clock as $4(u^2+d_1)(u^2+d_2)$, $d_1\le d_2$. Then

$$
d_1+d_2=H+3p,\qquad d_1d_2=3p^2+2Hp-\delta,\qquad
J_0=\frac{2}{T_*\sqrt{d_2}}K(1-d_1/d_2).
$$

The discriminant is $(H-p)^2+4p^2(H-X)/(p+X)>0$. Compute $d_1$ from the product rather than by subtraction. For $X\to0$ or $X\to\infty$, put $a_s=sT_*\sqrt H$. In the small $p$ tail, $d_2/H=1+O(p/H)$ and $d_1/H=(2p/H)[1+O(p/H+p/X)]$. Using $K(1-\epsilon)=\log(4/\sqrt\epsilon)+O(\epsilon|\log\epsilon|)$ gives

$$
p_s/H\sim8e^{-a_s},\qquad
d_s(X)\sim64\frac{H^3}{X}e^{-2a_s},\qquad
W_s(X)\sim128T_*\frac{H^{7/2}}{X}e^{-2a_s}.
$$

For justification at the inverse root, first use the monotone clock to bracket $p_s/H$ between $e^{-2a_s}$ and $e^{-a_s/2}$ for both tails. In this bracket $p/X$ is exponentially small times a power, since $H/X=1+X^{-3}$. Substitution in the elliptic expansion then shows $\log(p_s/H)=\log8-a_s+o(1)$, with errors bounded by polynomial factors times $e^{-a_s/2}$. The logarithmic expansion of $K$ and its differentiated remainder give $\partial_{\log p}J_0\sim-1/(T_*\sqrt H)$. The logarithmic derivative of the width tends to 2. This proves the weight estimate and exponential bounds for successive $s$ derivatives. The same expansion with $X$ derivatives gives exponential bounds multiplied by powers of $X+X^{-1}$ on the two tails. Local regularity at finite positive $X,\delta$ follows directly by differentiating the regularized positive integral, using $J_{0,v}<0$ for inversion. In the fold chart, $\partial_\nu X=-c_i/g'(X)$ and its iterates have at most polynomial growth on the tails. Dominated differentiation proves $C,\Phi$ smooth on $s>0$, $\nu\in\mathbb R$. Strict positivity of the integrands gives $C>0$.

A second regular quadrature uses $z^2=\sqrt X-\sqrt L$. In it

$$
\frac{dX/dz}{\sqrt{g(X)-g(L)}}=
\frac{4(\sqrt L+z^2)}
 {\sqrt{(2\sqrt L+z^2)\,[8+4(X+L)/(X^2 L^2)]}}.
$$

The explicit Jacobian avoids loss of digits at the moving edge. The code switches to the proved leading asymptotic expression for the width kernel in the far-tail regime as a floating approximation. Independent integrations and switch tests assess its numerical error at selected arguments.

## Model tails in inclination

For $\nu\to+\infty$, $L\sim2/\sqrt{c_i\nu}$. Define

$$
M(s)=\int_0^\infty g'(X)W_s(X)\,dX,\qquad
D_+(s)=\frac{2S_*}{\sqrt{c_i}}M(s).
$$

On $g(X)\ge-c_i\nu/2$, $\sqrt{\nu}/\sqrt{g(X)+c_i\nu}$ is uniformly bounded and tends to $1/\sqrt{c_i}$. The remainder has $X=O(\nu^{-1/2})$. In the $Z$ chart it has length $O(\sqrt\nu)$ and exponentially small $W_s$, even after multiplication by $\sqrt\nu$. These arguments are uniform for compact $s$ by the tail estimates. Consequently

$$
C(s,\nu)\sim D_+(s)\,\nu^{-1/2}.
$$

As $D_+(s)>0$, a finite nonzero $\nu^{-1}$ leading coefficient is excluded.

For $\nu\to-\infty$, $L\sim c_i|\nu|/8$. Let $a=2sT_*$ and $y=\sqrt X-\sqrt L$. For each bounded $y$, the fold difference is asymptotic to $16\sqrt L\,y$. On substitution, the weighted integral after removal of $L^{11/4}e^{-a\sqrt L}$ tends pointwise to $1024S_*T_*e^{-ay}/\sqrt y$. A majorant is a constant times $(1+y)^6e^{-ay}/\sqrt y$. Indeed $g(X)-g(L)\ge8(X-L)$ and $X=(\sqrt L+y)^2$, and the large-$X$ weight has the preceding uniform exponential estimate. Integrating gives

$$
C(s,\nu)\sim1024S_*T_*\sqrt{\frac{\pi}{2sT_*}}\,
              L(\nu)^{11/4}e^{-2sT_*\sqrt{L(\nu)}}.
$$

Keeping $L(\nu)$ exact eliminates any need to subtract nearby large inclination terms. This is a model-tail statement. It does not assume a joint physical limit at diverging negative offset.

## Ordinary single-order full shell

For $i$ in a fixed compact subset of $(i_*,\pi/2]$, let $d=\Theta_*(i)>0$ and $S_*(i)=S_o(1,2,3,i,d)$. Then, uniformly in $s$ and such $i$, the exact geometric area obeys

$$
G_{\kappa,n}(i)
=b^7\frac{2S_*(i)}{\sqrt d}M(s)\,[1+o(1)] .
$$

This extends and consolidates the Stage 9 ordinary domain $50^\circ\le i\le85^\circ$ using its radial-clock estimate. The key tail step is the single-order inverse derivative. Stage 6/7 give the necessary width $w\le b^4d_{\tilde s}(X)$ with $\tilde s=c s_0/2>0$ and consequently $w\le Db^4$ for a fixed $D$. Stage 9 §4 gives $-\partial_{\log w}N\ge m/\sqrt h$ at fixed $x$ for all $h<h_0(D)$, using the positive radial coefficients and the bounded period correction, with $h=x+\kappa^2/x^2$. This estimate is inclination independent. Reduce $h_0$ in the ordinary compact domain so that $\Theta_i\ge d/2$ for all widths up to $Db^4$. The observer phase $F(\arcsin(\cos i/\sqrt{u_+})\mid u_+/u_-)/(2K)$ then has a width derivative bounded by a compact-angle constant times $w$, including the equator. Therefore $-E_v\ge m'/\sqrt h$. The connected width interval in this region has at most one root per exact phase and polar sign. Stage 30 event coarea bounds the single-order normalized density in $dX\,dt$ by a constant times

$$
\frac H X\sqrt H\,d_{\tilde s}(X).
$$

Both tails are integrable by the model width estimates. On $h\ge h_0$, the entire selected set has the exponentially small Stage 7 area bound before normalization. Compact event convergence from Stage 30 and tightness establish the full-shell result. This argument does not infer the extra power of $b$ from a differentiated cumulative error. A geometric rate across a wide finite-spin grid is not supplied by the asymptotic proof. [Stage 9 direct radial-clock lower bound, §§4–6](../stage9/整数单阶全壳的直接导数下界.md) · [Stage 7 far support and screen bound](../stage7/全壳屏幕极限与尾部控制.md)

## Common physical overlap on the visible side

Take any physical sequence $b\downarrow0$, $\nu\to+\infty$, $b^2\nu\to0$, with $i=i_*+b^2\nu$. Put $d=\Theta_*(i)$ and $Q=d/b^2\to\infty$. In this **joint** regime,

$$
\frac{\sqrt d}{b^7}G_{\kappa,n}(i)\longrightarrow 2S_*M(s)
\quad\text{in the sense of a difference tending to zero,}\qquad
\frac{G_{\kappa,n}(i)}{b^6 C(s,\nu)}\longrightarrow1.
$$

Here and in the ordinary theorem the coefficients are evaluated at the actual $s=nb$. The proof controls the moving inner visibility fold. For $i\to i_*$ and small $h$ the exact potentials give $\Theta_i=d+8x-4\kappa^2/x^2+O(h^2+w)$ uniformly. On $X\ge A/\sqrt Q$ for a sufficiently large fixed $A$, the negative term is bounded by $d/4$ after allowing for the $O(h^2)$ correction, and $\Theta_i\ge d/2+4x$ for $h\le h_0$ after reducing $h_0$. The high-order bound $w\le Db^4$ makes the width error $o(d)$. The complementary polar formula makes $|\partial_v\varphi_\sigma|\le Cw/\sqrt d$ at fixed $x$, so the same radial-clock domination applies. Its integrable envelope after multiplication by $\sqrt d$ is the preceding ordinary envelope. Each fixed compact $X$ has $\Theta_i/d\to1$, and its normalized limiting kernel is $S_*g'(X)W_s(X)$ per sign.

For $X<A/\sqrt Q$ and $h\le h_0/2$, use the fold chart. Here $Z^2\le Q+O(1)$ on visible roots, since $-4\kappa^2/x^2+O(h^2)$ is bounded above by a constant times $x$. Stage 9's derivative at fixed $\Theta_i$ holds here, uniformly as $\Theta_i\to0$. The chart can be extended for each represented $Z$ across $0<w\le Db^4$ within $h\le h_0$: at a given root with $h\le h_0/2$, bracket the label by $x(1-\epsilon)$ and $x(1+\epsilon)$ for a small fixed $\epsilon>0$. These labels remain in $h\le h_0$ and their changes in $\Theta_i$ at fixed width are bounded below in magnitude by a constant times $h$, from $\Theta_x\ge8h/x$. The full width variation costs $O(Db^4)=o(h)$ since $h\gtrsim b^2$. Thus strict radial-label monotonicity supplies a connected common graph at that $Z$. A root per sign and phase is unique on the graph because the fixed-fold event clock is strictly decreasing. Events outside $h\le h_0/2$ can use the far estimate at that fixed threshold. By the exact folded density, the normalized inner contribution is bounded by

$$
C_0\sqrt Q\int_0^{O(\sqrt Q)}
 \sup_{0<X<A/\sqrt Q}\{\sqrt H\,d_{\tilde s}(X)\}\,dZ=o(1).
$$

Here $\Theta_x\ge8h/x$ cancels the impact factor and the model weight is exponentially small in $\sqrt Q$ up to powers. The far area suppression remains negligible. This establishes the common interval $1\ll\nu\ll b^{-2}$ without exchanging limits, with $d/(c_i b^2\nu)\to1$. The proof concerns relative leading convergence. [Near-fold derivative and initial phase, Stage 9 §5](../stage9/整数单阶全壳的直接导数下界.md)

## Large-order concentration of the model peak

The model peak has a second analytic scaling as $s\to\infty$. The small-$p$ bracket used above is uniform in $X$ for large $s$ because $a_s\gtrsim s(\sqrt X+X^{-1})$ dominates every polynomial factor from $H/X$. Define $\psi(X)=2T_*\sqrt{H(X)}$, $X_*=2^{1/3}$, $\psi_*=\psi(X_*)$, $\nu_*=-g(X_*)/c_i$, and $a_*=\sqrt{\psi''(X_*)/2}>0$. At a moving edge $L=X_*+\ell/(a_*\sqrt s)$ with bounded $\ell$, the small-$p$ clock expansion holds uniformly on a fixed neighborhood of $X_*$ as $s\to\infty$. If $f(X)=128T_* H(X)^{7/2}/X$, then

$$
C(s,\nu)\sim
\frac{2S_*\sqrt{g'(X_*)} f(X_*)}{\sqrt{a_*}}\,
s^{-1/4} e^{-s\psi_*}\,
\mathcal F(\ell),\qquad
\mathcal F(\ell)=\int_0^\infty t^{-1/2}e^{-(\ell+t)^2}\,dt .
$$

Indeed $u=a_*\sqrt{s}(X-X_*)$ gives Gaussian concentration, and the fold factor supplies $(u-\ell)^{-1/2}$ and $s^{1/4}$. Outside a fixed neighborhood of $X_*$, the exponent has a strict positive gap and the amplitude is bounded by a polynomial in $X+X^{-1}$. Its Abel integral is exponentially small uniformly in the edge. For one direct bound on such an exterior contribution, put $y=g(X)$, use the uniformly integrable exponential envelope for the weight, and split $0<y-g(L)<1$ from the rest. The first part uses the sup norm times the integrable $y^{-1/2}$ singularity and the second uses the $L^1(dy)$ norm. Inside the neighborhood the integrand admits a Gaussian bound $e^{-c u^2}/\sqrt{u-\ell}$, whose integral goes uniformly to zero as $|\ell|\to\infty$. This confines global model maxima and the crossings at half their height to bounded scaled $\ell$ for large $s$. On bounded scaled windows the Gaussian limit is uniform by dominated convergence.

The profile satisfies $\mathcal F''+2\ell\mathcal F'+\mathcal F=0$, by integration by parts in $t$. It is positive, vanishes at either infinity, and at any stationary point $\mathcal F''=-\mathcal F<0$. This proves a unique profile maximum at $\ell_p$ and two simple half-height crossings $\ell_-<\ell_p<\ell_+$. Thus the original model has leading peak location and full width at half maximum

$$
\nu_p(s)=\nu_*-\frac{g'(X_*)\ell_p}{c_i a_*\sqrt s}+o(s^{-1/2}),\qquad
\operatorname{FWHM}_\nu(s)\sim\frac{g'(X_*)(\ell_+-\ell_-)}{c_i a_*\sqrt s}.
$$

The scaled limiting profile gives these asymptotics for any maximizing point and any pair of half-height crossings on opposite sides of the maximum. It makes no global uniqueness claim at arbitrary finite order. A proof of this further large-$s$ regime for the finite-spin physical area would require control uniform in unbounded $s$.
