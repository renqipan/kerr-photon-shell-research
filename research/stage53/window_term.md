# Leading effect of a discontinuous longitude window

Use the variables and hypotheses of the [second-order derivation](second_correction.md). The following argument concerns $Q_m-\overline Q_m$, where the bar replaces $f(-\Psi)e^{im\Psi}$ by its full-cycle average $F_m$ while keeping the entire finite geometry, including the moving transmission boundary. Both moments use the *same* unmasked reference sphere area. The result applies to a fixed annulus of positive width and a fixed mode. Constants can deteriorate as the annulus shrinks.

Write $\Psi=C_o\Delta\phi-\Omega_o D$, $C_o=1-2\Omega_o$ and $C=\lim C_o>0$, with $\Omega_o$ the observer's frame angular velocity. Extend $w$ by zero off the disk. Index all its jumps, including the two rims, by $j$, and write $\Delta_j=w(y_j^-)-w(y_j^+)$. The finite spherical jump is $y_j(x)$, with $y_j=y_j(0)$ and constant $y_j(x)$ at the rims. At sign $\sigma$ define the endpoint phase $\psi_{\sigma j}=\Psi_{\rm sph}(X,y_j(X),\sigma)$ at the fold. Finally let

$$
\mathcal L_m(\theta)=
\sum_{k\ne 0}\frac{F_{m-k}}{ik\sqrt{|k|}}\,
\exp\{ik\theta-i\,{\rm sgn}(k)\pi/4\}.
$$

The series is absolutely convergent. For a fixed top-hat window its tail in absolute value is $O(K^{-3/2})$ after mode $K$.

**Window result.** With $h=\sqrt X\sim(s\tau_{\rm edge}/n)^{1/3}$,

$$
Q_m-\overline Q_m=
\frac{h^{7/2}}{2T_*(2C)^{3/2}}
\sum_{\sigma,j}\Delta_j r_m(y_j)e^{i\sigma\beta_m}
\mathcal L_m(\psi_{\sigma j})+o(h^{7/2}).
$$

This is an oscillatory term of order at most $n^{-7/6}$. The coefficient can vanish by cancellation. It lies below the smooth $O(h^3)$ remainder in the quadratic moment formula. The finite blocking shift is $O(h^2)$ but the phase slope is $O(h^{-2})$, so freezing $y_j(X)$ at $y_j$ inside $\psi_{\sigma j}$ can change the leading window coefficient by order one.

## Two integrations in radius

As in [Stage 50, step 3](../stage50/first_correction.md), discard the tail above $u=\sqrt{K\log(1/h)}$ and use the smooth spherical intercepts on the retained core. The combined error can be made $O(h^N)$ for any prescribed $N$ by taking $K$ sufficiently large. The physical discontinuity in the longitude test is allowed because the total length of the radial preimages of phase intervals of width $\epsilon$ about its edges is $O(\epsilon)$. The same estimate at a blocking jump follows from the nonzero slope of the blocking clock. This reduction makes it unnecessary to differentiate the original width errors.

At fixed sign write $A(u,y)$ for the spherical unmasked disk density in $(u,y)$ in reference units, multiplied by $\exp\{im(D-D_{\rm c})/2\}$, excluding $w$. This includes the factor $2u$ from $z=u^2$. Its limit at the fold is

$$
A(0,y)\ \longrightarrow\ \frac{1}{\sqrt\pi T_*}r_m(y)e^{i\sigma\beta_m}.
$$

The amplitude, two $y$ derivatives and one $u$ derivative are bounded by $P(u^2)e^{-c u^2}$ on the core for a fixed $c>0$. Indeed the fold square root has canceled against $2u$ and the residual sky factor is smooth in $x$ after factoring out its common size. The logarithmic derivative of the exponential is $-2u\,\gamma'(x)/\gamma'(X)=O(u)$, the other width and normalizing factors have bounded logarithmic derivatives in $x\partial_x$, and $n\partial_u H=O(hu)$. The launch offset is $u\sqrt{\ell_e}$ times a smooth bounded factor. The subtraction in the radial gap and the fixed endpoints give the same bounds for its slow phase. For the rapid phase the radial derivative of Stage 50 gives

$$
\Psi_y=2C_o/x+O(1),\qquad \Psi_{yy},\,\Psi_{yyy}=O(1).
$$

The bounds follow in $C^2$ for the slope remainder since the fixed annulus stays away from the limiting horizon and the potential ratio equals $1+O(x)$ there in $C^2$. Along a moving jump $\partial_u(\Psi_y^{-1})=O(h^4u)$ by differentiating the same rational kernels. Hereafter $\Psi$ denotes the spherical phase.

The mean-zero periodic function $f(-\theta)e^{im\theta}-F_m$ has the continuous mean-zero primitive

$$
\mathcal H_m(\theta)=\sum_{k\ne0}\frac{F_{m-k}}{ik}e^{ik\theta}.
$$

The series is absolutely convergent, and $\mathcal H_m$ itself has a bounded periodic primitive. On each constant-transmission interval integrate once by parts using $\mathcal H_m(\Psi)$. The total of the boundary terms is

$$
\sum_j\Delta_j\int
\frac{A(u,y_j(x))}{\Psi_y(u,y_j(x))}
\mathcal H_m(\Psi(u,y_j(x)))\,\mathrm du .
$$

The remaining integrand is $-w\,\partial_y(A/\Psi_y)\mathcal H_m(\Psi)$. A second integration by parts in $y$ costs another factor $O(h^2)$ because the amplitude already has a factor $O(h^2)$ through its first radial derivative. The result including the new boundary terms is $O(h^4)$ after integration in $u$.

## The fold endpoint

Along each jump put $\psi(u)=\Psi(u,y_j(x))$. On the retained tube,

$$
\psi'(0)=O(1),\qquad \psi''(u)=-4C h^{-3}[1+o(1)]
$$

uniformly. To see this, the largest term is $C_o n\varphi(x)$ with $\varphi(x)=2T_*/x+O(1)$, $\varphi'(x)=-2T_*/x^2+O(1)$, and $\varphi''(x)=O(x^{-3})$. Its second derivative in $u$ equals $2C_o n\ell_e\{\varphi'(x)+2\ell_e u^2\varphi''(x)\}$, where $n\ell_e=h/T_*[1+O(h^2)]$. The $nH$ term gives only $O(h)$ since $H'$ and $H''$ are bounded on this tube. These derivative estimates follow from the smooth polar integrals and the impact formulas with $\kappa^2=O(X^9)$.

For clarity, the residual azimuth on one leg has the finite-spin expression

$$
-\int_x^{R-1}
\frac{a[(1+2/x)t+x]}
     {(t^2-\kappa^2)\sqrt{(t-x)^2+4(1+x)(t+\kappa^2/x^2)}}\,\mathrm dt .
$$

At $\kappa=0$ this is $[W(t)/(xt)]_{t=x}^{R-1}$ with $W(t)=\sqrt{4t+(t+x)^2}$. The absolute integrand, also after up to two $x\partial_x$ derivatives at fixed $t$, is bounded by a constant times $x^{-1}t^{-3/2}$. This follows from $t\ge x$, $t^2-\kappa^2\gtrsim t^2$ and the square root being at least $2\sqrt t$. The lower-limit terms have size $O(x^{-3/2})$ also after one further logarithmic derivative. The upper endpoints are either fixed or smooth functions of $x$ with bounded first two derivatives by the blocking equation. Thus the integral and its first two logarithmic derivatives are $O(x^{-3/2})$. The residual gap has a weaker singularity by its subtracted kernel. Converting to $u$ derivatives with $x=X+\ell_e u^2$ bounds the residual second derivatives by $O(h^{-1}P(u^2))$. The signed half-turn azimuth is $O(x^{-1})$ with the same logarithmic derivative bounds. The launch azimuth is $u\sqrt{\ell_e}/x$ times a smooth bounded factor. This is the only term with a possible linear dependence on $u$ at the origin, and its derivative there is bounded. This proves the asserted curvature.

For $B=A/\Psi_y$ along the jump the supremum and the integrated absolute derivative in $u$ are $O(h^2)$. Where $|\psi'|\le h^{-3/2}$ the length is $O(h^{3/2})$ by the curvature bound. On the complementary intervals integrate by parts with the bounded periodic primitive of $\mathcal H_m$. Monotonicity gives total variation $O(h^{3/2})$ for $1/\psi'$ there. Both pieces are $O(h^{7/2})$. Equivalently, away from the fold $z=0$ this is a nonstationary phase estimate. The square-root density at that edge limits the gain.

For the leading coefficient set $u=h^{3/2}v$. Uniformly on each fixed $0\le v\le L$,

$$
h^{-2}B\to\frac{r_m(y_j)e^{i\sigma\beta_m}}{2C\sqrt\pi T_*},
\qquad \psi(h^{3/2}v)=\psi(0)-2Cv^2+o(1).
$$

Beyond $L$ the preceding integration by parts gives a uniform $O(h^{7/2}/L)$ bound. The same tail argument applies to the quadratic comparison integral. The continuous primitive allows the phase replacement on compact intervals even when $\psi(0)$ lies on a window edge. Termwise evaluation is justified by absolute Fourier summability and the uniform bound $O(|k|^{-1/2})$ on truncated Fresnel integrals. With

$$
\int_0^\infty e^{-2ikCv^2}\,\mathrm dv
=\frac{\sqrt\pi}{2\sqrt{2C|k|}}e^{-i\,{\rm sgn}(k)\pi/4},
$$

this yields the formula above.

## Finite-order diagnostic

The leading coefficient can be inaccurate for the available low orders. A second diagnostic keeps the finite $u=0$ radial amplitude in the *first* integration by parts. It also retains its radial derivative integral. With $B_\sigma(y)=A(0,y)/\Psi_y(0,y)$ and $w_X$ the finite transmission, it uses

$$
\widehat{\delta Q_m}=
\frac{\sqrt\pi h^{3/2}}{2\sqrt{2C_o}}\sum_\sigma
\left[
\sum_j\Delta_j B_\sigma(y_j(X))\mathcal L_m(\psi_{\sigma j})
-\int w_X(y)B_\sigma'(y)\mathcal L_m(\Psi(0,y))\,\mathrm dy
\right].
$$

This has the same leading asymptotic term. The integral costs $O(h^4)$ before its prefactor by radial integration by parts, since $\mathcal L_m$ also has zero mean. No higher accuracy theorem follows from this substitution. The [numerical comparison](results.md) tests both formulas against direct masked integration at two finite orders.
