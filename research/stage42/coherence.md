# A time harmonic survives integration over the subcritical edge

## Full-shell result for a thin equatorial flash

Keep the moving subcritical limit, both screen signs, the reference exterior return band, and the endpoints $R_s=10M$, $R_o=30M$ of [Stages 37–41](../stage41/flash_limit.md). Thus $s=nb$ is in a compact positive interval, $L\to\infty$, $b^2L\to0$, and the exact visibility edge is $x_e\sim b^2L$. The flash is simultaneous at stationary source time zero. Restrict its latitude to $|\theta_s-\pi/2|\le c x_e/2$ for a fixed $c>0$, and give it a fixed nonnegative longitude profile $f(\phi_s)$ with positive azimuth average. We allow continuous $f$, or bounded piecewise continuous $f$ with discontinuities on a null set, including a rectangular patch. Let $\Omega_o=M\omega_o$ be the actual circular receiver angular velocity, or zero in the fixed-longitude convention. All elapsed times $\mathsf t=\Delta t/M$ and frequencies below are in mass units. Set

$$
D=\mathsf t-2\Delta\phi,\qquad
\Psi=\Delta\phi-\Omega_o\mathsf t,\qquad
\phi_s=\phi_{o,0}-\Psi\pmod{2\pi}.
$$

Let $H_\kappa(x)$ be the exact spherical-orbit value of $D$ accumulated in one polar half-period at the label $x$. It tends to $H_*=\mathcal H_*=2.16217949143315\ldots$ from Stage 32. Use the phase

$$
\chi=(1/2-\Omega_o)\mathsf t-\phi_{o,0}
-\frac12[nH_\kappa(x_e)+J_*]\pmod{2\pi},\qquad
J_*=\sum_{R=10,30}\int_1^R\sqrt{\frac{r+3}{r-1}}\,dr .
$$

Under the whole-shell normalized selected solid angle, at any fixed integer harmonic $m$,

$$
\mathbb E_f[e^{im\chi}]\longrightarrow
\frac{\displaystyle\int_0^{2\pi}f(\phi)e^{-im\phi}\,d\phi}
     {\displaystyle\int_0^{2\pi}f(\phi)\,d\phi}
\cos\!\left(\frac{mH_*}{4}\right).
$$

The selected area relative to $G_{\kappa,n}$ is $c x_e\,\bar f/(T_*\sqrt3)\,[1+o(1)]$. The same circular law holds jointly and independently of the slow radial variable $z_e=(x_0-x_e)/\ell_e$, which retains its Gamma law. The cosine comes from summing two equally weighted polar branches. On each branch separately the phase law is the longitude profile reflected and translated by $\pm H_*/4$. For the symmetric window $|\phi_s|\le0.30$ (modulo $2\pi$), the magnitude of the first harmonic tends to $\operatorname{sinc}(0.30)\cos(H_*/4)\simeq0.845$ with $\operatorname{sinc}(u)=\sin u/u$. With uniform longitude the limiting harmonic is zero. The frequency corresponds to a coordinate period $4\pi M/(1-2\Omega_o)$.

This is a resolved limit of the normalized geometric arrival measure at a specified period. It establishes survival of periodic modulation after full radial integration. It makes a different prediction from the smooth, slow time envelope of Stage 40. The statement by itself gives neither an instrument signal-to-noise estimate nor a pointwise finite-spin pulse train. The thin flash amplitude is proportional to $x_eG_{\kappa,n}$, with $G_{\kappa,n}$ exponentially suppressed in this regime.

## Why radial shear preserves this phase

Write $K_D=((r-1)(r+1)+(1-a)^2)P/\Delta$ for the radial kernel of $D$. For spherical impacts at $r_c=1+x$, use

$$
P_c(r)=(r-1)(r+1)+x^2-2\kappa^2(1+1/x),\qquad
K_D^c(r_c)=2r_c(r_c+1)+2r_c(1-a)^2/x .
$$

On every bounded concentration interval the difference $K_D^c(r)-K_D^c(r_c)$ is bounded by $C(r-r_c)$. Indeed its $r$ derivative is bounded on the two fixed legs by the displayed expression for $P_c$, $\Delta\asymp(r-1)^2$, and $\kappa^2/x^3=o(1)$. The effect of the displaced impact on $K_D$ is $O(w/x)$, so its integrated contribution is $O(nw/x)=o(1)$ by $w\le Cx^2e^{-cn\sqrt x}$. Subtract the spherical saddle term $K_D^c(r_c)\Lambda$ before taking the limit. If $h=r_t-r_c=x p$, the positive root quotient of Stage 37 gives $\mathcal R\ge c(r-r_c)^2[x+(r-r_c)]$ for $r-r_c\ge2h$. The subtracted integral there is dominated by $C(r-r_c)^{-1/2}$. For $h\le r-r_c\le2h$ the scaled quotient bound gives an integral $O(\sqrt{x}\,p)$. Both estimates are uniform over the layer and both event signs. Pointwise for fixed $r>1$, $K_D^c(r)\to(r+1)^2$ and $\mathcal R\to(r-1)^3(r+3)$. The radial residual tends to $J_*$ by dominated convergence.

At a fixed source latitude in the shrinking equatorial strip, the exact terminal polar phase is $n+j_\sigma+O(x_e)$, with $j_-=0$ and $j_+=1$. The initial phase is $1/2+O(\sqrt{\ell_e})$ on bounded $z_e$. The angular part of $D$ is even in $\cos\theta$. Its incomplete integral from the central phase to a turn is exactly half the spherical half-period contribution, up to the vanishing endpoint and impact shifts. The latter contribute $O(nw)=o(1)$. Combining with the radial saddle term gives, uniformly on the bounded concentration interval,

$$
D=nH_\kappa(x_e)+J_*+(j_\sigma-1/2)H_*+o(1).
$$

Here replacing $x$ by $x_e$ in the spherical term costs $O(n\ell_e)+O(nw)=o(1)$, since $H_\kappa'(x)=O(1)$ from the exact saddle kernel above and the regular polar integrals. In contrast, the raw time spread has order $Mx_e^{-3/2}$. The exact identity $(1/2-\Omega_o)\mathsf t=\Psi+D/2$ explains why that large spread does not erase the longitude phase in $\chi$.

## Radial averaging for the shrinking strip

The fixed-mask theorem alone cannot handle division by the shrinking area. First fix $0<d<K<\infty$ and use coordinates $(z_e,\theta_s)$ on each sign. The exact terminal-phase equation can be written

$$
\frac{\Lambda}{T}=n+j_\sigma-\frac12+\zeta_\sigma(\theta_s;\ell,q,a)-\epsilon_\sigma,
$$

where $\zeta_\sigma$ is the signed central polar phase at emission and $\epsilon_\sigma$ is the launch shift from the turn. The source coordinate is in the interior of both polar traverses, so $\zeta_\sigma$ is smooth with bounded derivatives and $|\partial_{\theta_s}\zeta_\sigma|=1/(T\sqrt{\Theta(\theta_s)})$. For $z_e\in[d,K]$, the complementary amplitude for $\epsilon_\sigma$ bounds its partial $x_0$ derivative by $C[1+(x_0-x_e)^{-1/2}]$ at fixed $v$, and its partial $v$ derivative by $Cw$ at fixed $x_0$. The positive clock slope from Stage 37 gives a unique width at this latitude, with $\partial_{x_0}v=O(n/\sqrt x)$ there. To obtain the latter estimate use $|\lambda_r\Lambda_x|\le C(1+|\log(w/x^2)|)/x$, $|\log(w/x^2)|=O(n\sqrt x)$ and $1/|E_v|=O(\sqrt x)$. The launch derivative adds at most $C\sqrt x/\sqrt{x_0-x_e}$ to this bound, which is smaller than $n/\sqrt x$ on the core. Reanchoring yields $\partial_{x_0}x=1+o(1)$ because the direct chart error is $O(w/x)$ and the $v$ term costs $O(w n/\sqrt x)$.

On this chart the radial time derivative at fixed $\theta_s$ satisfies

$$
x_e^{3/2}\partial_{z_e}\mathsf t=-4+o(1).
$$

For clarity, decompose $\mathsf t$ into $n\tau_\kappa(x)$, the radial residual $x^{-3/2}J_t(x,v)$, and the corrections from the polar phase and the displacement of the impacts. Here $J_t=x^{3/2}\sum_R\int (K_t(r;\ell)-K_t^c(r_c))\,d\lambda$. In the Stage 41 fixed-turn integration coordinate $u$, its numerator is $x[K_t(r;\ell)-K_t^c(r_c)]$. At fixed $v$ its logarithmic $x$ derivative, like its value, is $O(\min(1,p+u^2)+w/x)$. This follows by writing $r=1+x(1+p+u^2)$ in $P/\Delta$, using $p_{\log x}=O(p)$, and subtracting the saddle value. For $p+u^2\le1$ the rescaled spherical kernel and its mixed derivative in $\log x$ and $p+u^2$ are bounded. For $p+u^2\ge1$ the factor $x/(r-1)$ and fixed outer endpoints bound both derivatives. The positive root quotient controls the corresponding derivatives of the denominator and the upper endpoint as in Stage 41. Hence $J_t=O(1)$ and $\partial_{\log x}J_t=O(1)$. Also $\partial_v J_t=o(1)$ at fixed $x$. The only possibly nonvanishing width derivative is the term with $A_v$ in the root quotient, whose normalized integral localizes at $u=O(\sqrt p)$. There the subtracted numerator tends to zero. The other terms are bounded by $C(p+w/x)(1+|\log p|)$ as in the exact phase-speed proof. Now $\ell_e/x\to0$ and $\ell_e\,\partial_{x_0}v=O(1)$, so all residual derivatives are negligible in the displayed scaled time slope.

The polar corrections to the saddle time include $K_t^c(r_c)O(1+nw)$ and smooth incomplete angular integrals. Differentiation of their launch phase on $[d,K]$ contributes $O((x_0-x_e)^{-1/2})$. In the scaled slope its cost is at most $C\sqrt{x_e\ell_e}$. The derivatives involving the width displacement of the impacts contribute at most $C[nw\sqrt{x_e}+w]$ after scaling, which tends to zero by the local width bound. Regular spherical impact derivatives in the incomplete angular terms are bounded. Thus the scaled derivative is that of $n\tau_\kappa(x)$, since $x^2\tau'_\kappa(x)\to-4T_*$ and $\ell_e\sim\sqrt{x_e}/(nT_*)$.

The same differentiated residual argument for $K_\phi$ gives $x_e^{3/2}\partial_{z_e}\Delta\phi=-2+o(1)$. The kernel uses $a$ in place of $r^2+a^2$ and the saddle derivative is $x^2\varphi'_\kappa(x)\to-2T_*$. Therefore $\Psi$ is strictly monotone on $[d,K]$ with derivative $-2(1-2\Omega_*)x_e^{-3/2}[1+o(1)]$, uniformly over the strip. The change to unwrapped $\Psi$ averages every bounded periodic term of zero mean, uniformly over the initial phase. This follows by replacing the inverse derivative by its constant leading value on any fixed subinterval and summing complete periods. A continuous radial weight can be approximated by a step function before refining the subintervals.

The null action gives an independent way to see the size of the remaining shear. Vary the ray endpoints at fixed source latitude and radius, observer latitude and radius, and emission time zero. With both endpoints on the varied null geodesic, the action variation has the boundary terms $-E\,d\mathsf t+L_z(d\phi_o-d\phi_s)=0$ in mass units. Consequently $dD=(\ell-2)d\Delta\phi$. On the radial layer $\ell-2=-x_e^2[1+o(1)]$, whereas $\partial_{z_e}\Delta\phi\sim-2x_e^{-3/2}$. Their product is $2\sqrt{x_e}[1+o(1)]$ on $[d,K]$. The impact approaching the inverse extremal horizon angular velocity is what makes the shear of the corotating phase vanish even as the elapsed-time shear diverges. This variation does not determine the two-sign phase offset, which follows from the polar half-period calculation above. [Endpoint check](check_fermat.py)

On the core, the Stage 37 width density is asymptotically uniform in event phase. Changing phase to $\theta_s$ gives the factor $1/(T_*\sqrt3)$, uniformly over the shrinking strip. To remove the core truncation, use the same latitude change of variables on the visible near strip up to a sufficiently small fixed $r_0$. The signed terminal latitude has a uniformly nonzero phase derivative near $\pi/2$ there. Indeed the polar potential is uniformly positive at the source equator, and the impact derivative along the width root is $O(w\sqrt x)$. Uniform upper and lower comparisons for the Stage 37 width and slope bound the phase density by its positive Laplace envelope. The strip restricts the phase integral of that envelope to length $O(x_e)$. After division by $x_eG_{\kappa,n}$ the near omitted mass is therefore bounded by the same normalized Laplace tails, which vanish as $d\downarrow0$ and $K\uparrow\infty$. The fixed-far shell mass is $O(e^{-c_0/b})=o(x_eG_{\kappa,n})$ since $\gamma_e\to0$ and $x_e\gtrsim b^2$. This argument supplies the relative selected tail missing from fixed-mask convergence.

Combining the radial average with the uniform gap expansion gives the stated Fourier law. Both signs have the same leading phase and radial weights after the longitude average. Their phases differ by $H_*/2$, producing the cosine. Bounded radial tests may be inserted throughout, giving independence of the circular law and the slow radial variable. The small polar strip is a geometric return selection at a fixed-radius sphere. A thin equatorial emitting disk would have a different intersection condition.
