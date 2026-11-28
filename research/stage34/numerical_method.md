# Independent finite-spin areas and return-law comparisons

The scene uses a local ZAMO at $R_o=30$, the first returning intersection with $R_s=10$, both polar signs, and the common reference band $0<w\le0.01$ on the physical spherical arc. The screen integrates solid angle. Integer $n$ counts polar turns and all predictions use the resulting $s=n\kappa^{1/3}$. The near-extremal sequences vary $\kappa$ between $10^{-2}$ and $10^{-7}$. They include a critical observer at $\nu=0$, a fixed ordinary observer at $60^\circ$ and a fixed subcritical observer at $42^\circ$. A separate sweep uses $a/M$ from $0.99$ to $0.999999$ and includes a low-order case at $a/M=0.998$.

## Independent reference solver

The reference module imports no earlier Kerr root, event or density implementation. It evaluates the exact Kerr potentials in mass units $M=1$. At each width it solves both roots of $\Theta_i(x,w)=0$. It uses $x=x_-(w)+(x_+(w)-x_-(w))\sin^2 u$, $0<u<\pi/2$, to absorb the inverse square-root Jacobian at both screen edges. The transformation $(u,w)\mapsto(x,w)$ has determinant $\partial_u x$ at fixed width, including when the visibility edges move with width.

About the spherical anchor $r_c=1+x$ the exact quartic uses $y=r-r_c$. The constant and linear terms are formed from the impact differences proportional to $w$. This retains the turning displacement even if $r_t-r_c$ is too small to add to $r_c$ in machine precision. If the constant term is positive, the solver first brackets the positive radial minimum and verifies that the potential there is negative. It then brackets the outer root to its right. The exact root-based radial denominator has square $A+Bz^2+4r_tz^4+z^6$ after $r=r_t+z^2$. The change $z=\sqrt{A/B}\sinh\xi$ resolves the small-width logarithmic part. Both legs use the exact finite endpoints.

Each sign scans a log-width mesh and a denser mesh near the width ceiling, then solves both integer-event boundaries within each detected sign-change interval. Each interval is classified by an exact clock evaluation at its midpoint. The solver integrates between event boundaries directly in $w$. The screen Jacobian is independently derived by differentiating the ZAMO projection slopes in $(\ell,\Theta_i)$ and applying the exact impact Jacobian and spherical sky measure.

The solver records empty, one-interval and multiple-interval samples, sampled departures from a monotone clock, the maximum selected width and the number of labels at which the lower width floor could remove event support. For the Stage 7 parameter domain the last effect is bounded by $\sqrt{10^{-230}}=10^{-115}$ sr, using the positive screen-area band bound. Branch coverage between the visibility edges is supported by the scans and quadrature replays. Exclusion of all sub-mesh event pairs at finite spin would require a separate interval argument. The inclinations used here differ from the documented two-band cases near the high-inclination inner fold. [Width-band estimate](../stage7/全壳屏幕极限与尾部控制.md) · [Two-band cases](../stage28/midpoint_branches.md) · [Reference solver](reference.py)

For the cap the solver evaluates the terminal polar point and the full separated unwrapped azimuth at each width node. It checks the actual number of turns and applies $\sqrt{1-z_s^2}\cos\phi_s>\cos(0.4)$. Simultaneous changes in radial, label and width resolution diagnose missed crossings in this discontinuous integrand. The full-shell rigorous benchmark interval remains the independently composed Stage 28 certificate.

## Comparison models

The joint models use the leading coefficients from Stage 31 and the [exact-order correction](first_correction.md) derived here. Evaluation at $s+bB_R$ preserves positivity and differs from adding the linear term by order $b^2$ in the normalized coefficient. The asymptotic coefficient is for the full shell. The finite-spin comparison keeps the common width ceiling even when it clips the exact event.

For the fixed-spin comparison let $\lambda^2=4r_c(x+\kappa^2/x^2)$ and $d=\sqrt{k_1}/\lambda$, where $\mathcal R(r_c,w)=-k_1w+O(w^2)$ and $k_1=4r_c^{3/2}x(1-\kappa^2/x^2)$. The local scattering turn satisfies $r_t-r_c=d\sqrt w+O(w)$. The spherical radial potential is $y^2(\lambda^2+4r_cy+y^2)$. Matching its primitive to the quadratic saddle gives

$$
\lambda\Lambda=-\log w+\mathcal K+o(1),\qquad
\mathcal K=\sum_{j=s,o}\log\frac{2 f(R_j-r_c)}{d},\qquad
f(y)=\frac{2\lambda^2 y}
{\lambda\sqrt{\lambda^2+4r_cy+y^2}+\lambda^2+2r_c y}.
$$

Here $(\log f)'=\lambda/[y\sqrt{\lambda^2+4r_cy+y^2}]$ and $f(y)/y\to1$ at zero. Each leg contributes a $\log 2$ from the inverse hyperbolic cosine at the simple turn. The model inverts this clock with the spherical polar half-period and initial observer phase at both bin edges. It clips at the common width ceiling and integrates the spherical-limit ZAMO density. The intercept is analytic and uses the same endpoints as the reference calculation.

The subcritical sequence compares $-\log G_n/n$ with the minimized extremal visible $\Gamma_i$ from [Stage 31](../stage31/subcritical.md). Its finite-area prediction uses the fixed-spin logarithmic model.

## Precision checks and prior data

The independent high-precision replay bisects the original potentials at 65 decimal digits. It uses direct radial quadrature and the full-amplitude observer phase. Eight rays across the three inclination regimes and down to $\kappa=10^{-7}$ pass exact count checks. The maximum absolute clock difference is $1.04\times10^{-10}$ turns and the largest relative turning displacement difference is below $1.59\times10^{-13}$. Reconstructed canonical momenta at sampled positions satisfy the null Hamiltonian with relative residual below $2.1\times10^{-16}$ and recover the Carter constant to absolute error below $9\times10^{-16}$. Energy and axial momentum are conserved inputs of the separated solver. These checks concern the separated constraints. [Precision records](results/precision.json)

Stage 6 supplies the endpoint intercept and historical randomized screen references. Stages 7 and 8 supply the width-band tail and exact event convention. The numerical replay reads the corresponding principal area cases in the 103-case ledger and preserves their existing intervals. The earlier broad-band and low-order screens retain their original domains. [Stage 6 estimates](../stage6/results/integer_area_estimates.csv) · [Stage 8 event results](../stage8/整数单阶、误差界与完成范围.md) · [Stage 28 ledger](../stage28/case_precision.md)
