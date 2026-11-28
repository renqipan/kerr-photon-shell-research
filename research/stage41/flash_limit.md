# Source selection and resolved longitude sweeps at the subcritical edge

## Physical question and result

The radial layer of [Stage 37](../stage37/negative_matching.md) and the screen–time law of [Stage 40](../stage40/edge_lapses.md) describe all rays of one polar order. A localized flash weights only the rays emitted inside its patch. It could select one side of the screen or one part of the propagation-time profile. Resolving this possibility matters more for interpreting the time law than improving a bound on the total area. An equatorial emitting disk would change the endpoint and the order definition, so it is a separate geometry. A fixed-subcritical area prefactor addresses how much signal arrives and leaves the within-order source selection question open.

Keep the Stage 37 reference exterior return band, $R_s=10M$, $R_o=30M$, and the exact half-open polar count $n$. Let $b=\kappa^{1/3}$, $s=nb$ in a compact positive interval, $i=i_*+b^2\nu$, and $L=g^{-1}(-c_i\nu)$ with $L\to\infty$ and $b^2L\to0$. Use the exact edge $x_e$, radial length $\ell_e=(n\gamma_\kappa'(x_e))^{-1}$, signed screen coordinate $\beta/B_e$ and deficits $D_t,D_\phi$ of Stage 40. Denote their triple by $Q$. Work in $M=1$ for the calculation and write $\mathsf t=\Delta t/M$. A flash is synchronized at Boyer–Lindquist source time zero and has a fixed spatial weight $f(\theta_s,\phi_s)$ on the source sphere.

On the reference screen the source position and the triple $Q$ converge jointly under the full-shell conditional solid-angle probability to

$$
p(d\theta\,d\phi)\otimes
\operatorname{Law}\bigl(Y,\,8+4Y^2,\,4+2Y^2\bigr),
\qquad Y\sim N(0,1/2),
$$

where the source occupation is the same probability as in the bounded critical layer,

$$
p(d\theta\,d\phi)=
\frac{\mathbf1_{\theta_-<\theta<\theta_+}}{T_*\sqrt{\Theta_0(\theta)}}\,d\theta\,
\frac{d\phi}{2\pi},
\qquad \Theta_0(\theta)=3+\cos^2\theta-4\cot^2\theta .
$$

For any fixed region $D$ with $p(\partial D)=0$ and $p(D)>0$, its selected area is $G_{\kappa,n}[p(D)+o(1)]$. After normalization by the selected area it has the same signed screen and centered time–azimuth law as the whole order. On either screen sign the polar trajectory covers a complete half-traverse. The slow part of the occupation is therefore latitude-dependent, with greater residence close to a polar turn. Meanwhile longitude is scanned increasingly rapidly within that very same order. The contrast of those scales explains both the reduced total weight of the flash and the preservation of its normalized leading profile.

This result holds for a common fixed observer longitude and for the reference circular ZAMO worldline at radius $30M$ and latitude $i$. In the latter case use an axial rotation of each member of the common screen to the actual reception event. For a simultaneous flash the source longitude is

$$
\phi_s=\phi_{o,0}+\Omega_o\mathsf t-\Delta\phi\pmod {2\pi},
$$

with $\Omega_o=M\omega_o$ the dimensionless angular velocity of the receiver. For the fixed-longitude convention $\Omega_o=0$. In the ZAMO convention $\Omega_o$ has a finite limit $\Omega_*$ with $1-2\Omega_*>0$ at $R_o=30M$. Stationarity and axisymmetry preserve polar phase, elapsed time and local sky weights under the rotation. The result is an arrival probability conditional on the geometric order, with an explicit optional transfer weight below. Photon-ring intensity autocorrelations and delays between **different** subimages use different measures. [Critical source occupation](../stage33/source_measure.md) · [Photon ring autocorrelations, §§5–7](https://arxiv.org/html/2010.03683) · [Light-echo geometry, §2](https://inspirehep.net/files/5b067e7eafdcebf95c682883126b14d2)

## Exact phase speed

Fix a bounded interval of $z_e=(x_0-x_e)/\ell_e$ in the near fold chart, where $\Theta_i(x,w)=\Theta_i(x_0,0)$. Use $v=\log w$ and within-bin phase $\eta\in[0,1]$. By Stage 37 there is a unique near root at every phase on each sign. On this interval $x/x_e\to1$, $x_v=O(w)$ at fixed $x_0$, and $w/x^2\to0$. If $E=\Lambda/T+\varphi_\sigma$ is the exact event clock then

$$
\lambda_r T_c E_v\big|_{x_0}=-1+o(1),
\qquad \lambda_r=2\sqrt{r_c(x+\kappa^2/x^2)} .
$$

Here $\lambda_r$ is the radial Mino-time exponent and $T_c$ is the spherical polar half-period. We show the paired radial slope estimate before angular corrections. Use the exact separated kernels $K_t=(r^2+a^2)P/\Delta$ and $K_\phi=aP/\Delta$ of Stage 40. With $r=r_c+x(p+u^2)$ and $p=(r_t-r_c)/x$, either radial leg is

$$
\lambda_r x\,\mathsf t_{j,r}
=\frac{2\lambda_r}{\sqrt x}\int_0^{u_R}
\frac{\widehat K_j(u)}{\sqrt{A+B u^2+C u^4+xu^6}}\,du ,
\qquad
\widehat K_j=xK_j,\qquad
u_R=\sqrt{(R-r_c)/x-p} .
$$

At fixed $x$, Stage 37 gives $p\asymp\sqrt w/x$, $p_v=O(p)$, $A\asymp p$, $B,C\asymp1$, $A_v/A=1/2+O(p)$, and $B_v,C_v=O(p)$. These bounds are uniform on the declared layer and hold on a neighborhood of the trial width. With $y=r-r_c$, write $P=2r_c(x^2-\kappa^2)/x+y(2r_c+y)-a(\ell-\ell_c)$. Here $\ell-\ell_c=O(w)$ and $\Delta\asymp(r-1)^2$. Consequently $\widehat K_j$ is bounded on the leg and $(\widehat K_j)_v=O(p+w/x)$ at fixed $u,x$. The latter follows from $r_v=xp_v$ and $\ell_v=O(w)$, since both partial derivatives of $K_j$ with respect to $r$ and $\ell$ are $O((r-1)^{-2})$ on the leg. The numerator derivative costs $O((p+w/x)(1+|\log p|))$ in the normalized integral. Endpoint motion costs $o(1)$ because $u_R\to\infty$ and $(u_R)_v=-p_v/(2u_R)$.

Writing $Q_r=A+B u^2+C u^4+xu^6$, the derivative terms with $B_v,C_v$ are bounded by $Cp(1+|\log p|)$. For example split at $u=1$ and use $Q_r\gtrsim p+u^2$ below 1 and $Q_r\gtrsim u^4$ above 1. The $A_v$ term is the same localized derivative that determines the clock slope. Set $u=\sqrt{A/B}\,t$. Its integrand after removing the constant prefactor is dominated by $C(1+t^2)^{-3/2}$. For bounded $t$, $r-r_c=O(xp)$, so $\widehat K_j\to k_j$ with $(k_t,k_\phi)=(4,2)$. Thus, compared with the clock integral in the same leg, the leading derivative is multiplied by $k_j$. The two-leg clock has $\lambda_r\Lambda_v\to-1$ at fixed $x$. Summing the two derivatives proves

$$
\lambda_r x\,\partial_v \mathsf t_{j,r}\big|_x=-k_j+o(1).
$$

To differentiate at fixed fold label, the additional term from the change in $x$ is $o(1)$ in this normalization. In fact all positive root-quotient coefficients have bounded logarithmic $x$ derivatives relative to themselves at fixed $w$, by the Stage 37 root estimates. At fixed $u$ the same is true of the prefactor $\lambda_r/\sqrt x$, and $|\partial_{\log x}\widehat K_j|\le C$. For the latter bound use $|\partial_{\log x}p|\le Cp$, $\partial_x\ell_c=O(x)$, and the expression for $P$ above, which gives $|\partial_{\log x}P|\lesssim r-1$. The upper endpoint has logarithmic $x$ derivative bounded by $C u_R$, with $u_R/\sqrt{Q_r(u_R)}$ bounded. These facts bound $\lambda_r x\,|\partial_{\log x}\mathsf t_{j,r}|$ by $C(1+|\log p|)$. Multiplication by $|x_v|/x=O(w/x)$ gives the claimed vanishing error.

For the angular terms, the separated angular coefficient is smooth on a compact polar-amplitude chart around the limiting impacts. Write the angular integral as its half-period mean times elapsed phase plus the difference of two periodic primitives with bounded first derivatives. At fixed $\Theta_i$, the initial phase has $v$ derivative $O(w)$ by the complementary amplitude formula. The derivative of the final phase has size $O(1/\lambda_r)$ from the exact clock. Differentiating the angular coefficient or its primitives with respect to the varying impacts costs $O(w)$, and the complete-period count is $O(n)$. Thus the angular derivative is $O(1/\lambda_r+nw)$, negligible after multiplication by $\lambda_r x$ since $w\le C x^2 e^{-c n\sqrt x}$ on the layer. Dividing the full lapse slopes by $E_v$ gives, uniformly on each bounded layer and the complete bin,

$$
x_e\,\partial_\eta\mathsf t\longrightarrow4T_*,
\qquad
x_e\,\partial_\eta\Delta\phi\longrightarrow2T_*,
\qquad
x_e\,\partial_\eta(\Delta\phi-\Omega_o\mathsf t)
\longrightarrow 2T_*(1-2\Omega_*).
$$

In particular there are asymptotically $T_*(1-2\Omega_*)/(\pi x_e)$ longitude windings in one exact polar bin. The fractional change in width over that bin is only of order $\gamma_\kappa(x_e)\asymp\sqrt{x_e}$. A small width change controls the logarithmic dwell time, and the angular rotation rate during the additional dwell approaches the angular velocity of the horizon, $M\omega_H=a/[2(1+\kappa)]\to1/2$. In the slope calculation this arises because both differentiated radial integrals localize at the same saddle and $K_t/K_\phi=(r^2+a^2)/a\to2$. The width, longitude and latitude vary on different scales even within one exact polar order. The proof uses the same event root for both derivatives and requires no second phase derivative.

## Polar occupation and averaging

By the positive Stage 37 coarea density, the width factor $w/|E_v|$ is $\gamma_\kappa(x_0)A_\kappa(x_0)e^{-n\gamma_\kappa(x_0)}[1+o(1)]$ uniformly on bounded $z_e$ and on both signs. The regular sky factors have relative $o(1)$ variation in $\eta$. Conditional on a fixed fold label and sign in that interval the phase density is therefore $1+o(1)$ on the complete bin. The exact terminal amplitude converges uniformly to the Stage 33 half-traverse, with its orientation determined by parity and sign. The occupation under $d\eta$ is $T_*^{-1}\Theta_0^{-1/2}d\theta$ in either orientation.

For completeness, let $\Psi=\Delta\phi-\Omega_o\mathsf t$ and $H_e=2T_*(1-2\Omega_*)/x_e$. The proven slope estimate gives $\Psi_\eta/H_e=1+o(1)$ uniformly. On any subinterval of the bin, change variables to $\Psi$. For a bounded periodic function of zero mean, replacing $d\eta/d\Psi$ by $H_e^{-1}$ costs $o(1)$ times its sup norm. With the constant Jacobian its integral is $O(H_e^{-1})$ times its sup norm by cancellation over complete periods. This holds for arbitrary initial longitude. For a fixed continuous function of both source coordinates, approximate the limiting latitude profile by a constant on each of finitely many $\eta$ subintervals, apply the preceding result to the longitude fluctuation, then refine the subintervals. This gives $p[f]+o(1)$ at each fixed fold label and sign, uniformly on the bounded layer. Boundary-null masks follow by continuous distance cutoffs or by the joint weak convergence below.

Stage 40 gives $Q=(\sigma\sqrt{z_e},\,8+4z_e,\,4+2z_e)+o(1)$ uniformly on bounded $z_e$, independent of phase to leading order. Apply the preceding averaging to a product of continuous source and bounded continuous screen–lapse test functions. Stage 37's relative area tail makes removal of the remaining shell cost arbitrarily small. The actual layer law of $(\sigma,z_e)$ supplies the Gaussian and its square. On compact sets any continuous joint test can be uniformly approximated by finite sums of product tests, and the same tail permits increasing the compact sets. For fixed masks approximate above and below and use $p(\partial D)=0$. Positive $p(D)$ permits division by the selected area. The assertion is weak and permits finite-spin deviations from the product.

## What the average resolves

The slope ratio also shows $\partial_\eta\mathsf t/\Psi_\eta\to2/(1-2\Omega_*)$. At a fixed layer label and sign take successive solutions in the same bin of $\phi_s=\phi_0\pmod{2\pi}$, with the pair inside the bin. Their elapsed times differ by

$$
\Delta t_{\rm adjacent}=\frac{4\pi M}{1-2\Omega_*}+o(M).
$$

This follows by integration over one interval of length $2\pi$ in unwrapped $\Psi$. Restore $G,c$ by replacing $M$ in time units with $GM/c^3$. The formula is for coordinate arrival time. The proper-time lapse of the reference circular receiver multiplies it by the limiting orbital lapse. At fixed observer longitude the spacing is the limiting horizon rotation period. Adjacent returns have different latitudes, with separation $O(x_e)$. Sampling a narrow angular sector therefore reveals structure at a fixed label even though the scaled full-shell time law averages the longitude. The spacing describes a family of returns at the same source longitude within one order. A pulse train seen after integrating over latitude and the full radial layer does not follow from this calculation.

There is a corresponding **latitude resolution scale** at any fixed interior latitude $\theta_0$ with $\Theta_0(\theta_0)>0$. Fix one sign and layer label. On the actual half-traverse, $|\partial_\eta\theta_s|\to T_*\sqrt{\Theta_0(\theta_0)}$ near $\theta_0$. This follows from the regular signed polar equation and the $o(1)$ impact derivative along the width root. A centered latitude interval of width $\delta_\theta\to0$ therefore scans unwrapped longitude through

$$
\frac{2(1-2\Omega_*)}{\sqrt{\Theta_0(\theta_0)}}\,
\frac{\delta_\theta}{x_e}\,[1+o(1)].
$$

If $\delta_\theta/x_e\to\infty$, fixed-label conditioning on this latitude interval gives uniform longitude. If $\delta_\theta/x_e\to c\in(0,\infty)$, subtract the actual longitude at $\theta_0$ on that branch. The unwrapped conditional longitude then approaches a uniform interval centered at zero, of length $2(1-2\Omega_*)c/\sqrt{\Theta_0(\theta_0)}$. Phase and density variation within the latitude interval are relatively $o(1)$ by the two slopes and the coarea estimate. After wrapping this is in general a nonuniform distribution, with the special whole-period lengths giving a uniform distribution. If $\delta_\theta/x_e\to0$, the centered longitude converges to zero in probability at that label. These resolution claims apply away from the polar turns. A shrinking source on the full shell would also require relative tail bounds after selection and radial phase control. The joint fixed-source theorem alone leaves that problem open.

## Bounded transfer weights

For the circular emitting surface of [Stage 36](../stage36/redshift_flux.md) the redshift is

$$
\mathfrak g=\frac{U_s}{\alpha_o}\frac{1-\Omega_o\ell}{1-\Omega_s\ell},
\qquad
U_s=\sqrt{-g_{tt}-2\Omega_s g_{t\phi}-\Omega_s^2 g_{\phi\phi}} .
$$

Use a fixed timelike velocity with uniform positive lower bounds on $U_s$ and $1-\Omega_s\ell$ on the accepted rays, and a specified bounded transfer or intensity weight continuous in the relevant endpoint and ray constants. For the concrete direction-independent bolometric weight $\mathfrak g^4$, $\ell\to2$ on each bounded layer and the weight converges uniformly there to a positive continuous function $\mathfrak g_*^4(\theta_s)$. Thus a fixed source patch has leading bolometric-weighted geometric area $G_{\kappa,n}p[\mathbf1_D\mathfrak g_*^4]$, and its fraction of the weighted whole sphere tends to $p[\mathbf1_D\mathfrak g_*^4]/p[\mathfrak g_*^4]$. Its normalized leading screen and time profile remains the same. The global bound on the transfer weight lets the area tail control the complement. This is the constant prescribed intensity weight for an instantaneous surface emission model. A time profile, unknown directional intensity or an accretion-layer self-occultation must be modeled separately.
