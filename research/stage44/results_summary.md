# Finite area enclosures and equatorial-disk harmonics

29 November 2026

## Critical cap

At $\kappa=10^{-3}$, $n=20$, $i=i_*$, the source sphere is at $R_s=10$ and the ZAMO is at $R_o=30$. The angular cap is centered at the equator and zero longitude with radius $0.4$ rad. The new enclosure gives cap area $[6.0299992,6.4298272]\times10^{-10}$ sr and fraction $[3.746353\%,4.031630\%]$. The relative half-width is below $3.668\%$, compared with $28.38\%$ in Stage 28. The independent finite-ray quadrature gives $3.85155\%$. [Outward assembly](results/cap_certificate.json) · [Independent quadrature](../stage34/results/caps.json)

The archived exact-order chart gives one width interval per screen sign on each small label strip. On $0\le Z\le8$ we cover the projection of those width intervals in $v_p=\log p$, where $p=r_t-r_c>0$ is the outer-turn displacement. For $r_c=1+x$, define

$$
\begin{aligned}
a_0&=p^2[p^2+4r_cp+4r_c(x+\kappa^2/x^2)],\\
a_1&=\sqrt{r_c}(x+4)p^2+2r_c^{3/2}(x+2)p
      +4r_c^{3/2}x(1-\kappa^2/x^2),\\
a_2&=1+(x^3-7x^2)/4+\kappa^2-2xp-p^2.
\end{aligned}
$$

The exact turning equation is $a_0-a_1w+a_2w^2=0$. The guard $a_1-2a_2w>0$ identifies the rationalized small root $w=2a_0/(a_1+\sqrt{a_1^2-4a_0a_2})$. Holding $Z$ fixed and differentiating its fold equation gives the change in width.

$$
\left.\frac{\partial w}{\partial v_p}\right|_Z
 =p\,\partial_pw\,\frac{\Theta_x}{\Theta_x+\Theta_w\partial_xw}.
$$

The code proves positivity of the fold derivative on the interval connecting every new patch to the canonical chart. At the new real roots the polynomial has a negative constant, a negative linear coefficient, and a positive cubic coefficient in $r-r_c$. Descartes' rule then identifies its unique positive root as the accessible outer turn. Patches cover both signs and integrate the actual cap and actual order condition in $(Z,v_p)$, with no longitude averaging on this part.

In each patch an affine shear of $v_p$ follows the central width. A complex Newton map around a scalar fold proposal has bound $q<1$ on its derivative and maps a complex disk of radius $r$ into itself by the strict inequality $|F(x_c)/D|+qr<r$. Iterating the map gives a holomorphic solution for the product of two Bernstein ellipses with parameter $\varrho=4$. To bound the radial integrals there, set $r-r_t=c\sinh^2 u$ with $c=(R_j-r_t)/\sinh^2 U$, where $U>0$ is a fixed real endpoint on the patch. Each finite section has the same real integration interval $[0,U]$ for all complex parameters. The square roots and angle primitives are bounded away from their branch cuts by the interval guards. The radial clock, azimuth up to the terminal polar primitive, and scaled positive sky density are interpolated on 15 Chebyshev nodes of each variable using ball arithmetic. In the corresponding Chebyshev expansion a function bounded by $M$ on the product ellipses has coefficients bounded by $4M\varrho^{-k-l}$. Interpolation aliases each one-variable Chebyshev mode to a mode bounded in absolute value by one on the real domain. Summing the discarded modes gives the tensor error bound $16M\varrho^{-15}/(1-\varrho^{-1})^2$. The final roundoff allowances cover conversion of coefficient balls, polynomial evaluation and positive rectangular sums. The polynomial is evaluated in dyadic cell coordinates. The recurrence error is bounded by the coefficients' absolute sum and the second-kind Chebyshev bound $|U_j|\le j+1$.

Monotonicity in terminal phase bounds the outgoing polar azimuth and latitude over the clock enclosure of a child cell. The latitude test gives a phase half-width about $2\pi k$ that depends on terminal phase. At the final refinement an affine azimuth is clipped against the cap interval enlarged and reduced by the interpolation, curvature and terminal phase errors. The area fraction for that affine phase is the difference of two CDF values of a sum of two uniform variables. The code uses an outward phase margin and positive upper charges for any remaining boundary region. In this part 808 complex patches and 876,827 leaves give the outward interval $[6.0299992,6.3490714]\times10^{-10}$ sr. The older azimuth average and bounded variation give an upper charge of $8.076\times10^{-12}$ sr for $8\le Z\le24$. The cap beyond the main chart contributes below $2.518\times10^{-17}$ sr. Ten checks compare the new chart to the exact event-phase chart and its independent terminal azimuth formula. [Implementation](cap_atlas.py) · [Atlas](results/cap_atlas.jsonl) · [Validation](results/validation.json)

## Moving subcritical edge

Use $b=2/n$, $\kappa=b^3$, $i=i_* - b^2g(L)/c_i$ and $\tau_{\rm edge}=b^2 L^{3/2}$. The finite-factor comparison $G_{\rm fe}$ retains the finite-spin spherical instability, finite endpoint intercept, sky factors and the exact fold slope. The certificate is for the full outward band and both screen signs. At $\tau_{\rm edge}=0.45$ all three area intervals have relative half-width below $0.094\%$.

| $n$ | $\log(G/\mathrm{sr})$ at $0.45$ | $G/G_{\rm fe}$ at $0.45$ | $G/G_{\rm fe}$ for $\tau_{\rm edge}\in[0.449,0.451]$ |
|---:|---:|---:|---:|
| 2560 | $[-457.19757,-457.19569]$ | $[1.00551,1.00740]$ | $[1.00323,1.00969]$ |
| 10240 | $[-1127.30082,-1127.29897]$ | $[1.00164,1.00349]$ | $[0.99961,1.00554]$ |
| 40960 | $[-2811.02545,-2811.02359]$ | $[1.00010,1.00195]$ | $[0.99816,1.00390]$ |

The reusable endpoint-intercept bound is applied after verifying its small-width, radial, angular and visibility conditions independently at each spin. The lower edge brackets differ by spin. In the new near chart $\gamma'$ stays positive up to $x=0.1$. The absolute necessary width below $x=0.1$ is less than $10^{-74}$ and the change of the fold label is bounded by $2w$. We factor out $e^{-n\gamma_e}$, integrate in $u=\sqrt{z_e}$, and include the positive near and far tails. On parameter cells the difference $\gamma(x_e+\ell_e u^2)-\gamma(x_e)$ uses the integral of $\gamma'$ between these correlated labels. The window results use 32 cells for each of the three spins. The finer single-scene interval at $n=2560$ from Stage 39 remains the tighter enclosure at that point. [Point certificates](results/edge_certificate.json) · [Window certificates](results/edge_window.json) · [Endpoint proof](../stage39/finite_error.md)

## Disk intersections and phase average

Let $[R_-,R_+]$ be a fixed equatorial annulus outside $R=1$, with $R_+<R_o$. For a given backward ray, the inbound and returning phases at an accessible radius $R$ are

$$
E_{\mathrm{in}}=\varphi_\sigma+\frac{1}{T}\int_R^{R_o}\frac{dr}{\sqrt{\mathcal R}},\qquad
E_{\mathrm{ret}}=\varphi_\sigma+\frac{1}{T}
   \left(\int_{r_t}^{R_o}+\int_{r_t}^{R}\right)\frac{dr}{\sqrt{\mathcal R}}.
$$

The integer phases in each leg's accessible annular interval are the disk intersections. The $n$-turn bin contains the single equatorial phase $n+j_\sigma$. For constant transmission $\mathfrak t$, weight that intersection by $\mathfrak t^{N_{\rm pre}}$, where $N_{\rm pre}$ counts earlier disk intersections along the backward ray. In the moving layer, the inbound phase tends to $1/2+[Y(R)-Y(R_o)]/T_*$, where $Y(R)=\tfrac12\sqrt{(R+3)/(R-1)}$. The first two inbound radii tend to $1.951644$ and $1.188845$. For fixed annular edges away from an integer limiting inbound phase, add $\lfloor[Y(R_-)-Y(R)]/T_*\rfloor$ returning crossings to the inbound count.

At fixed fold label, differentiating $E_{\mathrm{ret}}=n+j_\sigma$ gives

$$
\frac{dw}{dR}=-\frac{w}{\partial_v E_{\mathrm{ret}}\,T\sqrt{\mathcal R(R)}}.
$$

The moving-edge inverse slope and width scale are uniform on the annulus. Hence, in units of the area of the reference sphere at $R_s=10$, the radial weight tends to $dR/(T_*\sqrt{\mathcal R_*(R)})$, with $\mathcal R_*=(R-1)^3(R+3)$. The remaining gap after subtracting its common center is $J(R)-J(10)+(j_\sigma-\tfrac12)H_*$, with $J'=\sqrt{(R+3)/(R-1)}$ and $J(1)=0$. Longitude averaging is uniform on compact radial-layer intervals at fixed $R$. Piecewise continuous radial weights and the step changes in transmission can be included by removing small radial neighborhoods of their boundaries and then taking those widths to zero. For a separable emissivity $W(R)f(\phi_s)$ the normalized harmonic therefore multiplies the source longitude coefficient and the two-sign cosine by the radial average of $\exp(im[J(R)-J(10)]/2)$. The mass measure for this radial average is $W(R)\mathfrak t^{N_{\rm pre}^*(R)}dR/\sqrt{\mathcal R_*(R)}$. A positive total limiting mass is required for this normalization.

For $W=1$ and the longitude window centered at $0.7$ rad with half-width $0.3$ rad, the results are as follows. The finite entries are rounded spans for two independent scrambles with $2^{18}$ central samples per sign at $n=40960$.

| Annulus | $\mathfrak t$ | Limiting $A_{\rm d}/G$ | Limiting $|c_1|$ | Finite $|c_1|$ | Limiting $|c_2|$ | Finite $|c_2|$ |
|---|---:|---:|---:|---:|---:|---:|
| $[9.5,10.5]$ | $1$ | 0.00081 | 0.832 | 0.832 | 0.417 | 0.416–0.417 |
| $[3,18]$ | $1$ | 0.02440 | 0.365 | 0.365–0.370 | 0.104 | 0.111 |
| $[1.24,10]$ | $1$ | 0.11801 | 0.544 | 0.528–0.534 | 0.202 | 0.183–0.200 |
| $[1.24,10]$ | $1/2$ | 0.05338 | 0.632 | 0.620–0.627 | 0.230 | 0.214–0.231 |
| $[1.24,10]$ | $0$ | 0 | — | — | — | — |

The inner annulus always has one inward blocker in the limiting layer. For $R>2.86139$ it also has a previous return intersection there. The opaque model therefore has zero leading returning weight and no normalized coefficient from this layer. The wide transparent annulus also shifts the first-harmonic phase to about $1.69$ rad at $n=40960$, compared with the predicted $1.86$ rad. The phase center is shared with the reference spherical strip. In the finite quadrature the inverse-slope errors at selected rays are below $5.5\times10^{-11}$ in relative units and 84 intersection checks agree with independent monotone inversions. The largest complex harmonic change from $2^{16}$ to $2^{18}$ central samples at this order is $0.0191$ after rounding up. These numerical differences are resolution diagnostics for the geometric flash calculation. [Ray calculations](disk.py) · [Complex coefficients and resolution checks](results/disk_refinement.json)
