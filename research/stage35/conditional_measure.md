# Exact-order radial laws for the incoming section and the observer sky

Take $M=1$, $R_o=30$, $R_s=10$ and the common outward normal band $0<w\le0.01$ on the spherical arc $q_c\ge0$. An incoming ray starts at $R_o$, turns once on the exterior scattering branch and ends at its first outward crossing of $R_s$. Both definitions below count polar turns on that whole path, excluding launch and including arrival. The incoming ensemble ranges over the full launch sphere. The screen ensemble fixes one launch point and uses the local ZAMO solid angle. Each gives its own probability after restriction to exactly $n$ turns. This is a geometric selection without a source brightness weight.

## Three measures and their exact relations

Use the stationary, future-null spatial Hamiltonian $H=-p_t$ with canonical volume $d^3x\,d^3p$. At $r=R_o$, $H=E>0$ and $p_r<0$ define the incoming section. Its symplectic form is the pullback

$$
\omega_\Sigma=d\theta\wedge dp_\theta+d\phi\wedge dp_\phi,\qquad
d\mu_{\Sigma,E}=|d\theta\,d\phi\,dp_\theta\,dp_\phi|.
$$

The flux form can equivalently be obtained by integrating $\delta(r-R_o)\delta(H-E)(-\dot r)_+\,d^3x\,d^3p$, with $\dot r=\partial_{p_r}H$ and $(u)_+=\max(u,0)$. In the inward branch the energy constraint contributes $1/|\dot r|$ when eliminating $p_r$, cancelling the crossing speed. In particular the measure is the flux of the microcanonical volume per unit Killing time. For any transverse flow tube the microcanonical volume in a time interval $dt$ is $d\mu_{\Sigma,E}\,dt$. The reduced sections transport this form under first-crossing Hamiltonian flow.

Write $\ell=p_\phi/E$, $q=Q/E^2$, $\Theta=q+a^2\cos^2\theta-\ell^2\cot^2\theta$. On one polar sign $p_\theta=\sigma E\sqrt{\Theta}$ and $p_\phi=E\ell$, so their momentum Jacobian at fixed $E,\theta$ is $E^2/(2\sqrt{\Theta})$ in $(\ell,q)$. Use the actual polar half-period $T$ and full phase $\xi\pmod{2}$ measured in half-period units. The two sign charts join across the polar turns, with $|d\theta|/\sqrt{\Theta}=T\,d\xi$ on each traverse. In the common radial-label and width chart,

$$
d\mu_{\Sigma,E}
=\frac{E^2T}{2}\,B_o(x,w)\,dx\,dw\,d\phi\,d\xi,
\qquad B_o=\left|\frac{\partial(\ell,q)}{\partial(x,w)}\right|.
$$

The two signs and all launch positions yield $2\pi E^2 T B_o\,dx\,dw$ before selection. Polar turning points are integrable in $\theta$ and regular in phase. The axial and exactly equatorial coordinate degeneracies have zero incoming measure. [Stage 2 canonical section](../stage2/第二阶段研究记录.md#5-入射截面的真实测度) · [Stage 4 full-band section density](../stage4/全壳联合极限与时长界.md) · [Exact normal-band Jacobian](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers)

For the screen relation let $\alpha$ be the local lapse, $\omega_{\rm fd}=-\beta^\phi$ the dragging angular velocity, $h$ the spatial metric and $e$ the local ZAMO photon energy. Denote the orthonormal propagation direction by $\mathbf n$, and write the Killing-energy conversion as

$$
\mathcal D=\frac E e=\alpha+\omega_{\rm fd}\sqrt{h_{\phi\phi}}\,n^{\hat\phi}
=\frac{\alpha}{1-\omega_{\rm fd}\ell}.
$$

The canonical volume at the point is $dV_h\,e^2\,de\,d\Omega$. The inward normal speed per Killing time is $\alpha|n^{\hat r}|$. Eliminating $e$ using $\delta(E-e\mathcal D)$ gives the exact disintegration over proper surface area $dA=\sqrt{h_{\theta\theta}h_{\phi\phi}}\,d\theta\,d\phi$,

$$
d\mu_{\Sigma,E}
=dA\,\frac{\alpha E^2 |n^{\hat r}|}{\mathcal D^3}\,d\Omega .
$$

Thus the observer's unweighted angular measure is related to the fixed-position incoming flux by a direction-dependent Jacobian. Comparing with the momentum map gives, for each polar sign,

$$
d\Omega=\frac{S_o}{\sqrt{\Theta_i}}\,d\ell\,dq,\qquad
S_o=\frac{\mathcal D^3}{2\alpha|n^{\hat r}|\sqrt{h_{\theta\theta}h_{\phi\phi}}}.
$$

The local identities $\sqrt{h_{\theta\theta}h_{\phi\phi}}=\sqrt{\mathcal A}\sin i$ and $|n^{\hat r}|=\mathcal D\sqrt{\mathcal R_o/(\Delta_o\Sigma_o)}$ reduce this expression to the projection-slope formula of Stage 30. An observer sky can use directions opposite to propagation, with the same solid angle and the inward propagation direction used in $\mathcal D$. Here $R_o$ is outside the ergoregion and the relevant $\mathcal D$ is positive. On the fixed position, the normalization uses the conditional flux density per unit $dA$, since an individual point has zero area. [Stage 30 sky geometry](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers)

The intrinsic critical shell at fixed Killing time consists of spherical trajectories with $p_r=0$. Its four-dimensional symplectic volume includes the energy coordinate. On its regular part use $(x,E,\theta,\phi)$ and the two polar signs. The density with respect to $dE\,dx$ is obtained by integrating the momentum-map determinant

$$
\left|\frac{\partial(p_\theta,p_\phi)}{\partial(E,x)}\right|
=\frac{E}{\sqrt{\Theta_c}}
\left|\ell'_c(q_c+a^2\cos^2\theta)-\tfrac12\ell_cq'_c\right|.
$$

With $h_x=x+\kappa^2/x^2$, $r_c=1+x$, $T_c$ the spherical half-period and $I_2=\int_{\theta_-}^{\theta_+}\cos^2\theta\,d\theta/\sqrt{\Theta_c}$, the integrated density is the Shir–Hadar density reproduced in Stage 1,

$$
\rho_{\rm PS,E}(x)=\frac{8\pi E h_x}{a}
\left[\frac{r_c^2(r_c+3)}{x}T_c+a^2 I_2\right].
$$

Here fixing $E$ means taking a density in energy in the intrinsic volume. In the incoming measure it means eliminating the energy constraint on a transverse scattering section. For example, if $\rho_{\Sigma,E}(x,0)$ denotes the one-sided incoming density per unit width before event selection, then $B_o(x,0)=8r_c^{3/2}h_x/(ax)$ gives the exact check

$$
\frac{\rho_{\rm PS,E}(x)}{\rho_{\Sigma,E}(x,0)}
=\frac{r_c^2(r_c+3)+a^2x I_2/T_c}{2E r_c^{3/2}}.
$$

The ambient incoming measure of the locus $w=0$ is zero. The density comparison uses the small strip transverse to it. Shir–Hadar integrate intrinsic symplectic volume and also study near-shell thickening with an independent radial-position interval. The scattering calculation here eliminates the radial momentum through a transverse crossing, applies exact event selection, and optionally fixes the observer's launch position. [Shir–Hadar, §§III and V](https://arxiv.org/html/2510.23753v2) · [Stage 1 determinant and angular integration](../stage1/阶段研究记录.md)

## Conditioning and full-shell concentration

Let $A_{\kappa,n}$ be the selected incoming subset and $\Omega_{\kappa,n}(i)$ its sky counterpart. Explicitly, for a radial Borel set $B$ the conditional probabilities are

$$
P^{\Sigma}_{\kappa,n}(X\in B)
=\frac{\mu_{\Sigma,E}(A_{\kappa,n}\cap\{X\in B\})}{\mu_{\Sigma,E}(A_{\kappa,n})},
\qquad
P^{\Omega}_{\kappa,n,i}(X\in B)
=\frac{\Omega(\Omega_{\kappa,n}(i)\cap\{X\in B\})}{G_{\kappa,n}(i)}.
$$

Here $b=\kappa^{1/3}$, $X=x/b^2$ and $\delta=w/b^4$. Let $N=\Lambda/T$ with the two radial legs to the given finite radii. Define $\pi_n(N)=(1-|N-n|)_+$. The exact turn number is $\lfloor N+\xi+1/2\rfloor-\lfloor\xi+1/2\rfloor$. The fractional part of $\xi+1/2$ is uniform on $[0,1)$ under $d\xi/2$, so the fraction of phases with count $n$ equals $\pi_n(N)$. This formula for **one** order uses both sides of the fractional-duration level. The incoming radial measure is therefore exactly

$$
d\mu_{\Sigma,E}(A_{\kappa,n})
=2\pi E^2 \left[\int_0^{0.01} T B_o(x,w)\,\pi_n(N(x,w))\,dw\right]dx
$$

with the integrand restricted to the physical returning band.

In the limit with $s=nb$ in a compact positive interval, let $J_0(X,d_s(X))=s$, $v=\log\delta$, and $W_s=d_s/(-J_{0,v})$. Use $g(X)=8X-4/X^2$, $H_X=X+X^{-2}$, and $M(s)=\int_0^\infty g'(X)W_s(X)\,dX$. On each fixed positive compact $X$ interval the exact inverse of $N=n+u$, $-1\le u\le1$, satisfies $w/b^4\to d_s$ and $bN_v\to J_{0,v}$ uniformly. Also $B_o\to g'(X)$ and $T\to T_*$. The coarea multiplier is $w/|N_v|$, and $\int_{-1}^1(1-|u|)\,du=1$. Thus the limiting normalized incoming mass in $dX$ is $2\pi E^2T_*\,g'(X)W_s(X)\,dX$ after division by $b^7$.

For the physical complement, $N\ge n-1$ on the selected set, so the established width tube gives $w\le b^4d_{\tilde s}(X)\le Db^4$ for a fixed $\tilde s>0$. In $h_x<h_0(D)$ the fixed-$x$ radial clock bound $-N_v\ge m/\sqrt{h_x}$ applies over the connected width interval. One can use its single-branch coarea and $T B_o\le C h_x/x$ before integrating the triangular weight. The normalized density is then bounded by a constant times

$$
\frac{H_X}{X}\sqrt{H_X}\,d_{\tilde s}(X).
$$

The model tails are polynomial factors times $\exp[-c(\sqrt X+X^{-1})]$. For $h_x\ge h_0(D)$ the same necessary width and the far width bound give an exponentially small maximum width in $1/b$. The bound $T B_o\le C h_x/x$ and the bounded integral of $h_x/x$ on the physical arc then give $o(b^7)$ incoming mass there. The denominator has a uniform positive lower after division by $b^7$ by compact convergence. Consequently the full-shell asymptotic and incoming conditional law are

$$
\mu_{\Sigma,E}(A_{\kappa,n})=b^7\,2\pi E^2T_*\,M(s)+o(b^7),\qquad
p_\Sigma(X)=\frac{g'(X)W_s(X)}{M(s)}\quad (X>0).
$$

The screen concentration and normalized law follow from Stage 23 in the critical family and Stage 31 at fixed ordinary inclination. In particular for each ensemble and every $\varepsilon>0$ there exist $0<c<C<\infty$ so that the probability of $c\le X\le C$ is at least $1-\varepsilon$ for sufficiently small $b$. The result is uniform for the incoming and ordinary-screen compact positive order domains and on $1\le s\le6,\ |\nu|\le1$ for the critical screen. Conditional convergence can be read along sequences of $s,\nu$ with limits or as convergence to the corresponding moving model parameters against bounded continuous tests. On each such compact core the physical turning radius also satisfies $r_t-1=O(b^2)$. The fixed subcritical screen has a different mechanism, with its first visible labels at positive unscaled radii. [Stage 9 clock and tails](../stage9/整数单阶全壳的直接导数下界.md) · [Stage 23 critical support and complementary masses](../stage23/closure_proof.md) · [Stage 31 ordinary and model tails](../stage31/crossover_theory.md) · [Fixed subcritical regime](../stage31/subcritical.md)

## Comparing radial distributions

At any fixed ordinary visible inclination, the limiting sky law is $p_\Sigma$: the one-sign screen factor at the limiting impacts is a constant and cancels in normalization. The same equality holds asymptotically between solid angle and conditional flux **at the same observer point** in either the ordinary or critical family. The exact direction factor $\alpha E^2 |n^{\hat r}|/\mathcal D^3$ converges on each fixed event core to a positive constant, because the impacts approach $(2,3)$ and at the critical fold the two signs merge. At ordinary inclination its limit is the same for the two signs because the factor depends on $n^{\hat\phi}$ and $|n^{\hat r}|$, not the sign of $n^{\hat\theta}$. The factor is bounded on the physical screen band at the fixed exterior radius. The positive area tails therefore give convergence to zero of the total variation distance between those two normalized measures on the same selected sky, also after radial projection.

In the critical family set $L=g^{-1}(-c_i\nu)$ and $V_\nu(X)=g(X)-g(L)$. The critical observer law relative to the **all-launch** incoming law is

$$
\frac{dP^\Omega_{s,\nu}}{dP^\Sigma_s}(X)=
\frac{M(s)}{\displaystyle\int_L^\infty
g'(Y)W_s(Y)V_\nu(Y)^{-1/2}\,dY}\,
\frac{\mathbf1_{\{X>L\}}}{\sqrt{V_\nu(X)}} .
$$

On the visible interval the likelihood ratio is strictly decreasing, from infinity at the fold to zero at large radius. The integrable inverse-square-root singularity comes from the observer projection. In particular the critical sky is stochastically smaller in $X$ than the incoming law restricted to $X>L$. For a threshold $x>L$, the covariance of the increasing indicator $\mathbf1_{\{X>x\}}$ and decreasing weight $V_\nu(X)^{-1/2}$ under the truncated incoming law is strictly negative. This proves the strict cumulative inequality at every finite interior threshold. Relative to the **full** incoming law, the sky cumulative distribution starts below it at $L$, then crosses it exactly once at a finite threshold. Indeed the difference of densities is positive immediately above the fold and negative past the unique point where the likelihood ratio is one. The difference of cumulative distributions increases and then decreases above $L$, tends to zero at infinity, and is positive in the far tail. These statements quantify the distinct effects of excluding invisible launch labels and enhancing the visible fold.

For a fixed positive interval $[c,C]$ in $X$, the intrinsic shell density satisfies $\rho_{\rm PS,E}(b^2X)\to32\pi E T_*(1+X^{-3})$. Its unconditioned mass in that interval is $O(b^2)=O(\kappa^{2/3})$, and the total shell has a positive lower bound from a fixed exterior annulus. For exact-order scattering, the relevant width shrinks like $b^4$, its one-order slice has a further factor $b$, and the critical sky adds a fold factor $b^{-1}$. The normalized probabilities nevertheless concentrate in bounded scaled radii since large and small $X$ give exponentially narrow eligible widths. The two conclusions describe different integrations: loss of unconditioned intrinsic volume and dominance in the selected ensemble are compatible.

## Numerical checks

At $s=2$ and $\nu=0$, the critical visibility edge is $L=2^{-1/3}\simeq0.79370$. About $58.04\%$ of the all-launch incoming law then lies below $L$. The critical screen median is $1.01734$, compared with $1.60337$ for incoming rays restricted to visible labels and $0.67207$ for all incoming rays. The two full cumulative distributions cross at $X\simeq2.58233$.

| Inclination offset $\nu$ at $s=2$ | Visible edge $L$ | Incoming fraction below $L$ | Visible incoming median $X$ | Critical-screen median $X$ |
|---:|---:|---:|---:|---:|
| $-1$ | 1.77123 | 81.21% | 2.90463 | 2.13697 |
| $0$ | 0.79370 | 58.04% | 1.60337 | 1.01734 |
| $1$ | 0.48797 | 28.94% | 0.93833 | 0.63275 |

![Incoming and critical-screen conditional radial distributions](results/conditional_radial_laws.png)

The replay evaluates nine limiting laws and compares their normalization integrals with the separate Stage 31 quadratures. It directly compares the flux reconstruction of $S_o$ with the slope Jacobian at three choices of radius and direction. They agree to $2.3\times10^{-16}$ relative in these floating-point samples. A midpoint phase grid reproduces the triangular count probability to within one grid cell. The finite-spin incoming quadrature reuses the exact Stage 31 radial solver and integrates the actual triangular phase probability over the two clock intervals. On $0.45\le X\le4$ at $s=2$, the finite conditional mean goes from $1.18562$ at $b=0.1$ to $1.16485$ at $b=0.0125$, compared with the limiting core mean $1.16497$. The finite core section-mass coefficient approaches its limit more slowly, from about $333.63$ to $443.44$ compared with $463.74$ at $E=1$. These are compact finite-spin diagnostics. The full-shell result uses the separate positive tail bounds. [Code](reproduce.py) · [Numerical records](results/comparison.json)
