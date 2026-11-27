# Fixed subcritical inclination has a radial-instability log rate

Fix $i\in[\pi/6,i_*)$, the common positive normal band, and positive compact scaled orders as in the [WP2 theorem](crossover_theory.md). Define the extremal spherical impacts on $0<x<3$ by

$$
\ell_0(x)=2-x^2,\quad q_0(x)=(1+x)^3(3-x),\quad
\Theta_{0,i}(x)=q_0(x)+\cos^2i-\ell_0(x)^2\cot^2 i .
$$

The set $I_i=\{x:\Theta_{0,i}(x)\ge0\}$ is a closed interior interval. The derivative divided by 4 is $2+(3+2\cot^2 i)x-(1+\cot^2 i)x^3$, which has one positive zero and changes from positive to negative. The potential is negative at $x=0$ (fixed subcritical) and $x=3$, and positive at $x=\sqrt2$, so both edges are simple and $q_0>0$ throughout $I_i$. Define the half-period instability on this extremal annulus and its visible minimum by

$$
\Gamma_i=\min_{x\in I_i}\gamma_0(x)>0,\qquad
\gamma_0(x)=2\sqrt{x(1+x)}\,T(1,\ell_0(x),q_0(x)).
$$

The exact single-order geometric area satisfies the logarithmic law

$$
\lim_{\kappa\to0,\ nb\in[s_0,s_1]}
 \left(\frac{\log G_{\kappa,n}(i)}{n}+\Gamma_i\right)=0 .
$$

Equivalently $b\log G_{\kappa,n}(i)=-s\Gamma_i+o(1)$. This sharpens the superalgebraic bound at fixed subcritical $i$. The minimum runs over the entire visible spherical annulus and the theorem does not identify its exact finite-spin prefactor.

## Width near the visible extremal annulus

The necessary width bound $w\le Db^4$ holds before imposing visibility. A small fixed-radius region $x<\epsilon_i$ is invisible uniformly for small $b$. Indeed $\ell=2+O(x^2+\kappa+w)$ for $x>\kappa$, and $q\le(1+x)^3(3-x)/a^2+O(w)$, so the negative $\Theta_*(i)$ controls. Outside that region the exact $\Theta_i(x,w)$ and its $x$ derivative converge uniformly to $\Theta_{0,i}$ on the common physical arc. Their visible intervals at each sufficiently small $w$ are therefore contained in any fixed neighborhood of $I_i$. They have two transverse edges with uniform lower slopes, by simplicity of the limiting edges and uniform convergence of the first derivative. Such a neighborhood can be chosen compact in $(0,3)$ with $q_c$ bounded below.

On that compact radial neighborhood choose the accessible outer turn. At the spherical anchor write $y=r-r_c$. The small-width potential has the quadratic coefficient $\lambda_r^2+O(w)$, where $\lambda_r=2\sqrt{r_ch}>0$ is bounded below. Its value at $y=0$ is $-k_1(x,\kappa)w+O(w^2)$ with $k_1=4r_c^{3/2}x(1-\kappa^2/x^2)>0$ uniformly. The simple positive root satisfies $\rho=r_t-r_c=\sqrt{k_1w}/\lambda_r+O(w)$, differentiably in $\sqrt w$. After $y=\rho+u^2$ the exact each-leg integrand is $2(A+Bu^2+Cu^4+u^6)^{-1/2}$, with $A=2\lambda_r^2\rho+O(w)$ and $B=\lambda_r^2+O(\sqrt w)$. The endpoints stay away from the turn. Subtract the elementary quadratic integrand on a fixed interval in $u$ near zero. Its difference is bounded by a constant times $u^4/(A+Bu^2)^{3/2}$ there, integrable uniformly. The two legs together give

$$
\Lambda=-\lambda_r^{-1}\log w+O(1),\qquad
\partial_{\log w}\Lambda\to-\lambda_r^{-1}.
$$

For the derivative, on each leg set $u=\sqrt{A/B}\,z$ in its $A_v$ term. Dominated convergence with the positive quadratic denominator gives the factor $\int_0^\infty(1+z^2)^{-3/2}dz=1$. Since $A_v/A\to1/2$, that term tends to $-1/(2\lambda_r)$ on each leg. The $B_v$ contribution is $O(\sqrt w(1+|\log w|))$, and the higher coefficients and moving endpoint contribute $o(1)$. These estimates are uniform on the radial neighborhood. The polar period has $T=T_c+O(w)$ and $T_v=O(w)$. At any event, $E=n+O(1)$ with initial phase bounded. Thus $w=\exp[-n\gamma_\kappa(x)+O(1)]$, where $\gamma_\kappa(x)=\lambda_r T_c$ tends uniformly to $\gamma_0(x)$. On every closed strictly visible subinterval the phase derivative is $O(w)$ and $E_v\to-1/\gamma_0(x)$. [Established fixed-spin logarithmic mechanism](https://arxiv.org/html/1910.12873v2) · [Exact displaced Kerr potentials](../stage30/normal_form.md)

## Upper and lower screen estimates

For each $\epsilon>0$ all events have $w\le C_\epsilon e^{-n(\Gamma_i-\epsilon)}$ for small enough $b$. At each such $w$, $\int_{\Theta_i>0}(\Theta_i)^{-1/2}dx$ is uniformly bounded, because the two transverse edges have uniform slopes and visibility is bounded below on a compact interior. The other screen and impact factors are bounded, so integrating in $w$ proves the upper exponent $\Gamma_i-\epsilon$. Counting a possible thin boundary strip by a square-root bound in $w$ would lose a factor of two in this exponent.

For the lower exponent choose a closed interval of nonzero length in the strictly visible interior with $\gamma_0<\Gamma_i+\epsilon$. It exists by continuity even if the minimum is at an edge. For each $x$ and each sign in that interval, the event clock diverges at $w=0$ and decreases strictly for small positive width. Both phase boundaries occur there for large $n$. Its width difference is at least a fixed positive multiple of the lower width boundary since $|E_v|$ is uniformly bounded above and below and the phase interval has length one. That width is at least $c_\epsilon e^{-n(\Gamma_i+2\epsilon)}$. The solid-angle factor is positive and uniformly bounded below on the chosen interval. This yields the lower exponent, and $\epsilon\downarrow0$ proves the law.

This argument uses a compact exterior annulus at a fixed subcritical angle. The radial annulus and constants move as $i\uparrow i_*$. A relative physical matching statement in a growing negative $\nu$ window would need control of the exponential sensitivity of that motion and of the turning coefficient. The model-tail statement in [WP2](crossover_theory.md) remains distinct.

For comparison of the exponents alone, let $\Delta=-\Theta_*(i)\downarrow0$. The inner extremal visibility edge satisfies $x_e=\Delta/8+O(\Delta^2)$. The function $\gamma_0$ increases near $x=0$ since $\gamma_0=2T_*\sqrt{x}[1+O(x)]$ with a differentiable expansion. It is bounded away from zero on the remaining compact visible arc, so the minimum is at $x_e$ for sufficiently small $\Delta>0$. Thus $\Gamma_i\sim2T_*\sqrt{\Delta/8}$. This is consistent at the level of the two leading exponential scales with the model edge $L\sim c_i|\nu|/8$. Uniform relative matching on the physical negative side remains open.
