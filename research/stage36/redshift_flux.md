# Redshift-weighted single-order flux from a finite emitting sphere

Use $G=c=M=1$, $R_s=10$, $R_o=30$ and the same exterior returning ray band $0<w\le0.01$ as the geometric calculation. The observer is the finite-radius ZAMO at inclination $i$. The emitter is an ideal transparent thin spherical surface at $R_s$, with prescribed comoving intensity on the inward emission hemisphere. Each selected ray samples the single inward-emission crossing that reaches the observer after its exterior radial turn. The other crossing of this sphere has the opposite radial propagation direction and contributes zero in this prescription. Transport outside the surface is vacuum. The sphere is supported at fixed radius, so there is no free-fall assumption.

## Ray orientation and energy ratio

Let $p$ be the future-directed photon from emission to reception, with $E=-p_t>0$ and $\ell=p_\phi/E$. The exact separated quadrature runs the auxiliary future-directed ray inward from the observer and out to the source. Take the launch azimuth to be zero. Applying the Kerr isometry $(t,\phi)\mapsto(-t,-\phi)$ to that ray and reversing its parameter gives the physical future ray, preserving $E,\ell,q=Q/E^2$ and the number of polar turns. The terminal $\theta_s$ is unchanged, the physical source azimuth is $-\Phi$ and the emission time is $t_o-\Delta t$, where $\Phi,\Delta t$ are the auxiliary accumulated azimuth and time. The transformation maps the sky by a reflection that preserves solid angle. In the benchmark the equatorial cap is centered at zero azimuth, so its dot product can be evaluated using $\cos\Phi$.

For circular worldlines let $u=u^t(\partial_t+\omega\,\partial_\phi)$ and $U=1/u^t=\sqrt{-g_{tt}-2\omega g_{t\phi}-\omega^2g_{\phi\phi}}$ at the point in question. Then the local measured energy is $E(1-\omega\ell)/U$. The source angular velocity is $\Omega_s$. For the observer $\omega_o=-g_{t\phi}/g_{\phi\phi}$, and $U_o=\alpha_o=\sqrt{\Delta_o\Sigma_o/\mathcal A_o}$. Thus

$$
g=\frac{-p\cdot u_o}{-p\cdot u_s}
=\frac{U_s}{\alpha_o}\frac{1-\omega_o\ell}{1-\Omega_s\ell}.
$$

All metric factors in this formula are evaluated at the actual reception and emission positions. In particular $\theta_s$ and $\ell$ are those of the selected ray. Restoring mass units replaces the products of angular velocities and dimensionless $\ell$ by $M\omega_o\ell$ and $M\Omega_s\ell$. The normalization of $p$ cancels. [WP3 arrival conventions and time](../stage32/phase_time.md) · [Finite-radius observer geometry](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers)

Vacuum Liouville transport conserves $I_\nu/\nu^3$ along each ray. The unresolved specific and bolometric fluxes in the $n$-th turn bin are

$$
F_{\nu_o,n}=\int_{\Omega_n}g^3 I^{\rm em}_{\nu_o/g}(\theta_s,\phi_s,t_s)\,d\Omega,\qquad
F_{{\rm bol},n}=\int_{\Omega_n}g^4 I^{\rm em}_{\rm bol}(\theta_s,\phi_s,t_s)\,d\Omega.
$$

The intensity can also have local direction dependence if evaluated at the emitted ray direction. For the example below it is independent of direction on the inward hemisphere. The fourth bolometric factor follows by $d\nu_o=g\,d\nu_s$ on each ray. [Covariant vacuum transfer](https://arxiv.org/abs/1207.4234)

## Bounded weights and survival of geometric scaling

Write $P_{\kappa,n}=d\Omega/G_n$ on the selected sky. For either spectral convention let $W_\kappa$ denote the corresponding integrand weight, so $F_n/G_n=\int W_\kappa\,dP_{\kappa,n}$. A nonnegative uniformly bounded weight gives $F_n=O(G_n)$. If it has a positive lower bound on a subset of conditional probability bounded away from zero, then $F_n\asymp G_n$. The latter condition matters even when every individual ray has nonnegative flux.

For finite exterior endpoints, a source speed uniformly separated from light speed in the local ZAMO frame gives positive uniform bounds on its Doppler factor. Combined with the bounded finite-radius metric and physical impact band this gives positive uniform bounds on $g$. For a fixed circular velocity field take stationary, direction-independent intensity continuous jointly in position and emitted frequency on the accessed frequency interval. The same result holds for a bounded piecewise continuous prescription across fixed boundaries of zero limiting source measure. On every fixed event core, the Kerr metric data and velocities converge, $\ell\to2$, and the observed intensity converges to the limiting function evaluated at the actual source position, away from any such boundary. The positive geometric tail controls the omitted part. The [Stage 33 weak source theorem](../stage33/source_measure.md) then gives in the critical family

$$
F_n=\kappa^2 C(s,\nu)\bigl(p[W_*]+o(1)\bigr),\qquad
p[f]=\frac{1}{T_*}\int_{\theta_-}^{\theta_+}
\frac{d\theta}{\sqrt{\Theta_0(\theta)}}\,\frac{1}{2\pi}\int_0^{2\pi} f(\theta,\phi)\,d\phi .
$$

This statement is uniform in $1\le s=nb\le6$, $|\nu|\le1$ for the fixed model and observing frequency. A positive $p[W_*]$ preserves the $\kappa^2$ power. For a bounded positive weight the two-sided comparison with $G_n$ also preserves the $\kappa^{7/3}$ order of the fixed ordinary-inclination full shell and the logarithmic decay rate at fixed subcritical inclination. Those two-sided comparisons require only the bounds on the weight and the corresponding geometric results. [Ordinary geometry](../stage31/crossover_theory.md#ordinary-single-order-full-shell) · [Subcritical geometry](../stage31/subcritical.md)

## A moving footprint

Consider a fixed-shape brightness pattern on the same sphere rotating rigidly with fixed $\Omega_p$. Its pattern coordinate at emission is $\chi_s=\phi_s-\Omega_p t_s$. With the ray orientation above,

$$
\chi_s=-\Phi+\Omega_p\Delta t-\Omega_p t_o
=-(1-2\Omega_p)\Phi+\Omega_p D-\Omega_p t_o,\qquad
D=\Delta t-2\Phi .
$$

A corotating spot on the emitting shell can take $\Omega_p=\Omega_s=0.06$. The model is time dependent in the stationary frame even though its circular velocity field is stationary. On each fixed exact-event core, with $\eta$ the within-bin phase, the differentiated gap obeys $D_\eta,D_{\eta\eta}=O(1)$. For the radial part, the regularized difference kernel from Stage 32 and its first two derivatives at fixed $(X,\log\delta)$ are bounded on each scaled leg. Indeed $Y\ge Y_b\ge c>0$, $b^2Y$ stays bounded up to the fixed endpoints, and the potentially singular horizon denominator is $Y^2-b^2$. The positive regularized denominator bounds these integrals and derivatives by $O(b^{-1})$. Moving scaled endpoints give smaller bounded boundary terms. Along the exact root, $(\log\delta)_\eta=O(b)$ and $(\log\delta)_{\eta\eta}=O(b^2)$ from the smooth event inverse, with the corresponding fold-label derivatives smaller. The chain rule gives a bounded first and second derivative for the radial difference. Each angular difference is a sum of complete half-period integrals and smooth incomplete pieces. There are $n=O(b^{-1})$ complete terms, whose parameter derivatives receive the same width and label derivative factors. The explicit terminal phase derivatives of the incomplete pieces are bounded. This gives the claimed angular bounds as well.

When $|1-2\Omega_p|$ is bounded below, $\chi_s$ therefore has the same compact fast-phase estimates as $\Phi$, up to orientation and constant factors. The periodic-primitive argument of Stage 33 applies to the brightness as a function of $\chi_s$, including a fixed cap with zero-measure limiting boundary. The leading law is its average over pattern azimuth, with the actual retarded phase used in the finite image. This result covers the stated rigid pattern and bounded weights, with a separate argument required if $1-2\Omega_p$ approaches zero or if the pattern changes shape with spin. [WP3 time gap](../stage32/phase_time.md#first-term-in-the-co-rotating-lapse) · [Stage 33 averaging](../stage33/source_measure.md#deterministic-azimuth-averaging)

A compact replay at $Z=2.25$, $s=2$ checks both polar signs for $n=20,40,80,160$. The largest error in the ratio of retarded pattern increments to auxiliary azimuth increments decreases from $1.19\times10^{-3}$ to $1.87\times10^{-5}$ relative to the signed limiting ratio $-0.88$ in absolute units. The largest observed gap slope in the within-bin phase is below $3.70$. [Numerical records](results/flux.json)

## A singular velocity family

For a weight with no uniform upper bound, the positive geometric tail alone does not control the weighted tail. A sufficient additional condition is uniform integrability relative to $P_{\kappa,n}$, together with convergence of bounded truncations to an integrable limiting weight. Indeed, the expectation above a truncation $K$ has to vanish as $K\to\infty$ uniformly in the limit. If the limiting mean is zero, its first positive scale requires its own analysis. A shrinking cap with bounded brightness carries $o(G_n)$ flux whenever it is contained in neighborhoods shrinking to a point of zero limiting source mass. The bound follows by covering it with any fixed larger cap and applying weak source convergence before sending that cap radius to zero.

A concrete degenerating velocity example stays on the same sphere. Restrict emissivity to $|\cos\theta_s|\le1/4$. On this belt let the source move at prograde azimuthal speed $v_\kappa=\sqrt{1-\kappa^{2p}}$ relative to the source ZAMO, with $p>0$ fixed, and let its comoving bolometric intensity on the belt be constant. The velocity is timelike for every $\kappa>0$ and can be tapered outside the emitting belt. In the belt, the ZAMO azimuthal direction cosine is

$$
n_s^{\hat\phi}=\frac{\alpha_s\ell}{\sqrt{h_{\phi\phi,s}}(1-\omega_s\ell)} .
$$

The physical band has $|\ell|<7.2$ at the small spins under consideration. Since $\omega_s\le0.002$, $\alpha_s\le1$ and $\sqrt{h_{\phi\phi,s}}\ge 10\sqrt{15/16}$ on the belt, $|n_s^{\hat\phi}|<0.8$. The Lorentz factor is $\kappa^{-p}$, and the emitter measures the ZAMO energy times $\kappa^{-p}(1-v_\kappa n_s^{\hat\phi})$. Consequently $g=\kappa^p\widehat g_\kappa$ with $\widehat g_\kappa$ bounded above and below and converging on the selected cores. The belt has strictly positive limiting source mass in the critical family. In that family, $F_{{\rm bol},n}\asymp\kappa^{4p}G_n$, with a positive leading coefficient obtained using $\widehat g_*^4$ in the belt. At fixed positive observing frequency and Planck emission of fixed rest temperature there instead is a Wien upper bound $F_{\nu_o,n}/G_n=O(\exp[-c\kappa^{-p}])$ for some $c>0$. Thus degenerating timelikeness can remove the geometric flux scaling even when the geometric image is unchanged. [Physical impact-band bound](../stage7/全壳屏幕极限与尾部控制.md)

## Example: a uniformly hot rotating sphere

Take $\Omega_s=0.06$ in units $M=1$ and spatially uniform, prescribed comoving Planck intensity at temperature $T_s$. Every emitting point is timelike: at $R_s=10$, $-g_{tt}\ge0.8$, $g_{t\phi}\le0$ and $g_{\phi\phi}\le101.2$, so $U_s^2\ge0.43568$. The limiting equatorial speed relative to the source ZAMO is about $0.65c$. This is a supported rotating surface with a specified local inward intensity. Set $h\nu_o/(k_{\rm B}T_s)=3$. The normalized observed weights for the full sphere are

$$
W_\nu=\frac{g^3B_{\nu_o/g}(T_s)}{B_{\nu_o}(T_s)}
=\frac{\exp(3)-1}{\exp(3/g)-1},\qquad
W_{\rm bol}=g^4.
$$

The denominator of each reported fraction uses the flux from the entire sphere in the same order. The numerator uses the portion emitted within a tagged equatorial cap of radius $0.4$ rad centered at azimuth zero. The tag is by position at the emission event, and the rest of the sphere has the same temperature. The geometric fraction is the cap's share of the selected solid angle.

The limiting redshift rises with $z^2=\cos^2\theta_s$. In fact at fixed $a,\ell$, the factor that varies with source latitude is $U_s$, and

$$
U_s^2=1-\Omega_s^2(R_s^2+a^2)(1-z^2)
-\frac{2R_s[1-a\Omega_s(1-z^2)]^2}{R_s^2+a^2z^2}.
$$

For $0\le a\le1$ its derivative in $z^2$ is bounded below by $\Omega_s^2R_s^2-4a\Omega_s/R_s>0$ at these parameters. Both radiative weights increase with $g$. The cap's azimuth-averaged occupation decreases with $|z|$ and vanishes for $|z|>\sin0.4$. The covariance of the weight and this occupation in the limiting polar law is strictly negative. This gives a strict reduction of each limiting flux fraction relative to the geometric fraction. It explains the role of the stronger transverse time dilation nearer the equator.

| Exact-order cap share | Critical limit at $s=2$ | Finite benchmark $\kappa=10^{-3}$, $n=20$, $\nu=0$ |
|---|---:|---:|
| Geometric solid angle | 3.91970% | 3.85155% |
| Specific flux at $h\nu_o/(k_{\rm B}T_s)=3$ | 3.08090% | 3.01109% |
| Bolometric flux | 2.99962% | 2.92940% |

The finite benchmark gives $F_{\nu_o,n}/B_{\nu_o}(T_s)=9.83615\times10^{-9}$ sr and $F_{{\rm bol},n}/(\sigma_{\rm SB}T_s^4/\pi)=9.03162\times10^{-9}$ sr. In the critical limit the corresponding ratios per unit $G_n$ are $0.611151$ and $0.560764$. The limiting $g$ varies from about $0.79736$ at the equator to $0.92503$ at the polar turning latitude. The finite full-band ray samples include much less weighted exterior labels and span approximately $0.547$ to $0.984$.

The finite result uses both polar signs and the actual, unaveraged terminal cap indicator, together with the exact endpoint impacts and redshift. Three width and label refinements reproduce the Stage 34 geometric results. On the two finest grids the specific fraction changes by about $0.00134$ percentage points and the bolometric fraction by about $0.00162$ percentage points. The weight calculation was checked independently by contracting the two four-velocities with the Killing momenta at nine test points. A separate frequency integration checks the fourth bolometric factor. These are numerical quadrature and algebraic checks. The Stage 28 geometric cap certificate remains $[2.789957\%,5.000991\%]$, and the numerical refinements do not provide an interval certificate for either weighted fraction. [Replay](reproduce.py) · [Raw weighted results](results/flux.json) · [Geometric enclosure](../stage28/results/source.json)
