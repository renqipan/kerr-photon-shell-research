# Product limit for source position and return lapses

Let $M$ set the length and time units. Fix the reference exterior returning rays with $R_s=10M$, $R_o=30M$, $0<w\le0.01$, and condition the observer solid angle on exactly $n$ polar turns. Use $b=\kappa^{1/3}$, $s=nb\in[1,6]$, $i=i_*+b^2\nu$ and $|\nu|\le1$. Let $P_{\kappa,n,i}$ be the conditional solid-angle probability, $S_b=(\theta_s,\phi_s)$ the physical point of emission, and

$$
Q_b=(U_b,V_b)=\left(\frac{\kappa\,\Delta\phi}{2\pi},\frac{\kappa\,\Delta t}{M}\right).
$$

Here $\Delta\phi$ is the unwrapped positive-direction auxiliary propagation lapse as in Stage 32, with $\phi_s=\phi_o-\Delta\phi$ modulo $2\pi$ in the physical forward-emission convention. The sign change and constant rotation do not affect the limiting azimuth probability. Let $\mu_{s,\nu}$ be the Stage 32 law on $(U,V)$ and $p$ the Stage 33 source probability. Then

$$
\int F(Q_b)f(S_b)\,dP_{\kappa,n,i}
-\left(\int F\,d\mu_{s,\nu}\right)\left(\int f\,dp\right)\longrightarrow0
$$

uniformly in the stated $s,\nu$ family, for each bounded continuous $F$ and each continuous $f$. In particular the joint limit is $\mu_{s,\nu}\otimes p$ in the moving-model sense. The formula also holds for a fixed mask $f=\mathbf1_D$ with $p(\partial D)=0$. If $p(D)>0$, its weighted solid angle divided by $G_n$ tends to $p(D)$ and the **conditional** distribution of $Q_b$ among the selected rays tends to the same $\mu_{s,\nu}$ as before the mask. Thus a fixed cap alters the leading area and leaves the normalized leading-time law invariant. Joint statements about moments of $U_b,V_b$ also follow from their uniform shell bounds in Stage 32. [Return observables and global control](../stage32/phase_time.md) · [Source marginal](../stage33/source_measure.md)

## Proof

Take a phase-independent compact fold core $0\le Z\le Z_c$, with the signs and both phase endpoints included. On each sign use the exact order variable $t\in[0,1]$. Its rescaled density converges uniformly to $a_0(Z,s,\nu)$, independent of $t$. Stage 32 gives uniformly on this core

$$
Q_b=\big(h(Z,s,\nu),4\pi h(Z,s,\nu)\big)+O_{Z_c}(b).
$$

Its first error includes the shift from the exact root to the model event root. Continuity of $F$ on the common compact range therefore allows substitution of the limiting observable in the core integral with a uniformly vanishing error. Its value after this substitution is independent of the bin phase. Stage 33 proves on **each** such label and sign that phase integration of $f(S_b)$ converges uniformly to $p[f]$. For a Lipschitz $f$, first replace the latitude by its limiting complete half-traverse and use a bounded azimuth primitive with inverse phase speed $O_{Z_c}(b^2)$. The latitude traverse and the azimuth average give $p[f]$ irrespective of its orientation, parity and initial azimuth. Approximating continuous $f$ uniformly preserves the estimate. The positive normalized physical and model tails go to zero when the core grows, and the total normalized area has a positive lower bound. Thus the assertion holds on the full shell. For bounded Lipschitz factors the same proof on the core gives an $O_{Z_c}(b)$ error in the product of their bounded Lipschitz norms, plus positive tail and normalization errors. This core rate does not assert a global effective rate.

On the uniformly bounded observable range times the compact source sphere, uniform approximation by finite sums of product tests proves the joint weak statement. For a mask, continuous upper and lower distance cutoffs have a limiting occupation gap tending to zero by $p(\partial D)=0$. For signed $F$ apply the same cutoff error to $|F|$ using its uniform sup bound. Division by the convergent positive $p(D)$ gives the conditional law. The assertion concerns a fixed mask and the scaled leading law. At finite spin the same mask can change the observed normalized distribution. The direct diagnostics integrate the unaveraged cap indicator at each ray. [Replay](diagnostics.py) · [Finite records](results/source_time.json)

# Signed screen law in the moving subcritical layer

Use the Stage 37 reference geometry and its joint limit $s\in[s_0,s_1]\Subset(0,\infty)$, $L\to\infty$, $b^2L\to0$. Let $x_e$ be the spherical visibility edge, $\gamma_e'=\gamma_\kappa'(x_e)>0$, and $\ell_e=(n\gamma_e')^{-1}$. Put $\Theta'_e=\partial_x\Theta_i(x_e,0)>0$. In the finite observer conventions of Stage 30, define the signed tangent-sky coordinate and its scale by

$$
\beta=\sigma\sqrt{\frac{\Delta_o\,\Theta_i(x,w)}{\mathcal R_o(x,w)}},\qquad
B_e=\sqrt{\frac{\Delta_o}{\mathcal R_o(x_e,0)}\,\Theta'_e\ell_e}.
$$

Then, under the conditional solid-angle probability of the same exact order,

$$
\frac{\beta}{B_e}\ \Longrightarrow\ \frac{e^{-y^2}}{\sqrt\pi}\,dy .
$$

The variance of this limiting profile is $1/2$. For instance, the central 68.27% probability interval has asymptotic half-width $B_e/\sqrt2$ in this tangent coordinate. At the edge the angle relative to the local horizontal great circle scales as $\beta/\sqrt{1+\alpha_e^2}$, where $\alpha_e$ is the horizontal tangent coordinate at the spherical edge. Thus the corresponding angular probability width has the additional regular projection factor $1/\sqrt{1+\alpha_e^2}$. These are geometric, probability-based widths, independent of a specified surface brightness. In particular $B_e$ is of order $x_e^{1/4}n^{-1/2}$. [Moving-edge proof](../stage37/negative_matching.md) · [Finite screen conventions](../stage30/normal_form.md)

## Proof

In the fixed spherical fold label $x_0$, $\Theta_i(x,w)=\Theta_i(x_0,0)$. On any bounded interval of $z=(x_0-x_e)/\ell_e$, Stage 37 gives $x-x_0=o(\ell_e)$, $w\to0$, and equal leading solid-angle weights for the two signs after integration over the bin. The same boundary Laplace estimate with each individual sign retained gives the joint limit of $(\sigma,z)$: an equally weighted pair of signs times the $\mathrm{Gamma}(1/2,1)$ probability. On bounded $z$, the exact potential expansion and the regular observer projection give $\beta/B_e=\sigma\sqrt z+o(1)$ uniformly. The Stage 37 relative tail controls the omitted part for every bounded continuous test. Pushing the Gamma density through the two signed square roots gives $e^{-y^2}/\sqrt\pi$ with the displayed normalization.

For the signed canonical coordinate $\sigma\sqrt{\Theta_i}/\sqrt{\Theta'_e\ell_e}$ the same proof gives convergence of the densities in $L^1$. Indeed, for each $y\ne0$ the change of coordinate is independent of the order phase and has exact Jacobian $2\Theta'_e\ell_e|y|/\Theta_x(x_0,0)$. Substituting this into the pointwise boundary-layer density on the near sheet, with its sign-specific normalization, gives convergence to the Gaussian density. Those nonnegative densities have masses tending to one after using the complementary relative bound. Integration of the minimum of the density and the limiting density then gives $L^1$ convergence. Any additional far-sheet mass is negligible in total variation by its total mass bound. The statement for the actual tangent coordinate uses weak convergence and does not require differentiation of its width-dependent projection.

The scaled actual tangent coordinate also has convergence of every fixed polynomial moment. In the near part, $\Theta_i(x_0,0)\le C(x_0-x_e)$ and the regular observer factor is bounded. With the Stage 37 tail variable $t=n(\sqrt{x_0}-\sqrt{x_e})$, one has $(x_0-x_e)/\ell_e\le C(t+t^2)$ because $n\sqrt{x_e}\to\infty$. Thus every moment of $|\beta|/B_e$ is dominated by a polynomial times the integrable exponential envelope from the boundary Laplace proof. In the far complement the unscaled tangent coordinate stays bounded, $B_e^{-1}=O(b^{-1})$, and the normalized far mass is exponentially small in $1/b$. This establishes uniform integrability of the polynomial tests.

The finite checks compute the signed screen coordinate from exact impacts of each quadrature ray, rather than transforming sampled model values of $z$. They cover the archived paths $L=b^{-1}$ and $\tau=b^2L^{3/2}=0.45$, including their respective exact finite edges. [Replay](diagnostics.py) · [Signed-screen records](results/gaussian_screen.json)
