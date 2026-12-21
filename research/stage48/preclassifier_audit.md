# From a Kerr ray to the three certified fields

This is the analytic part of the finite critical-cap calculation. It specifies the inputs to the [integer classifier](classify.cpp) and the role of the interval checks in [atlas.py](atlas.py) and its [analytic kernel](../stage44/cap_atlas.py). The parameters are $\kappa=10^{-3}$, $\nu=0$, $n=20$, $R_o=30$, $R_s=10$, with the cap centered at the equator and zero longitude and of radius $0.4$ rad. The argument assumes the verified geometric strips, exclusions and outer bounds of Stage 11. It does not assume any previous decision about membership in the cap.

## Completeness and choice of the radial branch

For fixed sign use $Z=\sqrt{\Theta_i/\epsilon}$, $\rho=r_t-1-x>0$, $v=\log\rho$. Each inherited strip provides a joint cover of $x,w$ for order $n$. A positive sign-changing bracket encloses $\rho$ there. In the polynomial in displacement from $1+x$, the constant and linear terms are negative, the cubic and quartic terms positive. Whichever sign the quadratic term takes, there is precisely one positive root by Descartes' rule. With $r=1+x$ and $H=x+\kappa^2/x^2$ the equation at that root is

$$
c-B_q w+Jw^2=0,\qquad
c=\rho^2(\rho^2+4r\rho+4rH).
$$

The code checks $B_q-2Jw>0$ on the inherited covers, selecting the rationalized branch $w=2c/(B_q+\sqrt{B_q^2-4Jc})$. Subtracting a fixed linear shear from $v$ and taking outer bounds on every intersecting strip encloses all required labels. The shear can be any finite number. Adjacent endpoints are checked, and splitting translates the sheared center with the new $Z$ midpoint. The resulting parameter rectangles have disjoint interiors, with Jacobian $\Delta Z\Delta v$ from the unit square $[-1,1]^2$ where the deltas are half lengths. The larger rectangles include rays of adjacent orders, removed by the terminal phase test. A shared boundary has zero area.

For the implicit fold use $f(x)=\Theta_i(x,w(x,\rho))-\epsilon Z^2$. At a proposed center $x_0$ the complex check fixes a scalar $s_0\ne0$ and bounds $q=\sup|1-f'/s_0|$. The rectangular interval cover contains the disk of radius $r_0$ about $x_0$. The tests $q<1$ and $|f(x_0)/s_0|+qr_0<r_0$ give a contraction of that disk, uniformly on the product of the two Bernstein ellipses of parameter 4. The iterates converge locally uniformly and the root is holomorphic. Real inputs give a real solution by conjugation. Positivity of $f'$ on the real hull with the inherited $x$ range connects it to the physical solution. The physical guards check $x>\kappa$, the small positive width, the outer turn below 10 and the radial coefficient signs. At interpolation nodes a proposal in the real cover is enclosed using $|f|/\inf f'$, irrespective of its numerical convergence.

At fixed $x$, $w_\rho=\mathcal R'(r_t)/(B_q-2Jw)$. Implicit differentiation gives $f'=\Theta_x+\Theta_w w_x$. The area per $\mathrm dZ\,\mathrm dv$ therefore equals

$$
2\sqrt\epsilon\,S_o B_o\frac{\rho w_\rho}{\Theta_x+\Theta_w w_x}.
$$

Indeed the determinant from $(Z,v)$ to $(x,w)$ contains $2\epsilon Z$ which cancels the sky singularity $1/(\sqrt\epsilon Z)$. This also defines the value at the fold. The polynomial density is multiplied by $10^8$, undone once in the patch area.

## Why the complex estimates enclose the real node values

The fields are terminal phase $t=\mathcal E-(n+j_\sigma-1/2)$, azimuth excluding the final displacement from the equator, and the density above. At real nodes the [relative root brackets](../stage11/stable_roots.py) isolate four disjoint real roots. The two finite legs use the real Carlson forms for the clock and [horizon pole integrals](../stage9/ball_kerr.py). For each pole $r_h$, partial fractions apply to $a(2r-a\ell)/\Delta$, including the $-a$ term of the separated azimuth. No continuation of the four ordered real roots is needed.

Instead set $A=\mathcal R'(r_t)$, $D=\mathcal R''(r_t)/2$, $y=r-r_t=c_0\sinh^2 u$, where $c_0=(R-r_t)/\sinh^2 U$ for a fixed positive real $U$ chosen separately for each leg and patch. The contour has real parameter $0\le u\le U$ even for complex data. Then

$$
\mathrm d\lambda=\frac{2\,\mathrm du}{\sqrt{Q}},\qquad
Q=(A/c_0)\operatorname{sech}^2 u+[D+(4r_t+y)y]\tanh^2 u .
$$

These expressions follow by factoring the simple root before dividing. The azimuth integrand is $a(2r-a\ell)\,\mathrm d\lambda/\Delta$. Each of 24 subintervals bounds the absolute value on its entire length. The analytic square roots and finite divisions in the complex cover exclude intervening branch cuts and poles. In particular $\Re x>\kappa$ also suffices for the principal square root of $1+x$. This argument constructs holomorphic extensions agreeing with the real integrals.

For the polar motion put $V=u_+$, $W=-a^2u_-$, $m=-a^2V/W$, $K=K(m)$. Write

$$
s_i=\frac{\sqrt\epsilon Z\sin i}{a\sqrt{V(\cos^2 i+W/a^2)}},\qquad
q_i=\frac{s_i\sqrt{W/a^2}}{\sqrt{\cos^2 i+W/a^2}} .
$$

On the real fold $s_i^2=1-\cos^2 i/V$. The complementary Jacobi identity gives $\varphi_-=1/2-F(\arcsin q_i\mid m)/(2K)$, $\varphi_+=1-\varphi_-$. Complementing the initial third-kind integral about $\pi/2$ gives

$$
\Pi_i=\Pi(V\mid m)
-\frac{\Pi(-V/(1-V),\arcsin s_i\mid -m/(1-m))}
       {(1-V)\sqrt{1-m}}.
$$

The preterminal angular azimuth is $\ell[2n\Pi(V\mid m)+\sigma\Pi_i]/\sqrt W$. In the complex bound the complete integral is multiplied by $2n+1$ before adding the bound for the complement. For incomplete integrals the sine substitution runs from 0 to the complex sine along a line segment, with squared interpolation parameter in $[0,1]$. The code checks $\Re m<1$ and finite bounds with analytic square roots. Using $Z$ directly removes a spurious absolute value at the fold.

For a field bounded by $M$ on this product of ellipses, the cosine coefficients satisfy $|c_{jk}|\le4M\,4^{-j-k}$ by the Laurent expansion on the two circles. The degree-14 interpolant uses 15 first-kind nodes per axis. An omitted mode aliases to zero or a signed mode of norm at most one in each variable, so its contribution to the interpolation error is at most twice its magnitude. Summing over $j\ge15$ or $k\ge15$ gives the bound $16M\,4^{-15}/(1-1/4)^2$. The sum of distances of the interval coefficients from their stored dyadic values is added before rounding the error upward. No derivative of the interpolation error is used by the classifier.

## Terminal table and cap inequalities

For $t$ in the physical bin $[0,1)$, the signed amplitude satisfies $F(\chi\mid m)=K(2t-1)$. For odd polar parity the latitude reflects, which preserves this equatorial cap test. The identity $\operatorname{sn}^2(K/2\mid m)=1/(1+\sqrt{1-m})$ and the strict lower bound $V/(1+\sqrt{1-m})>\sin^2(0.4)$ exclude everything outside $[1/4,3/4]$. This also excludes adjacent orders in the enlarged cover. The signed displacement $\ell\Pi(V,\chi\mid m)/\sqrt W$ increases since $\ell>0$ and $0<V<1$. With $L=\sqrt{1-V\sin^2\chi}$, the allowed half-width is $\arccos(\cos(0.4)/L)$ when $L\ge\cos(0.4)$, empty otherwise. It decreases away from the equator on either side.

For $m<0$ the derivative of inverse $F$ is in $[1,\sqrt{1-m}]$. A floating amplitude proposal with magnitude below one is thus corrected by its interval residual times that derivative interval. Reflection supplies the negative half. Each terminal cell takes outer endpoints for the displacement, both endpoints for the minimum permitted width, and the equatorial entry for the maximum when it straddles $1/2$. Ambiguous latitude admission gives lower width zero. An empty upper entry requires strict exclusion. Rounding uses directed integer bounds at scale $2^{42}$. The classifier subsequently charges the table uncertainty, including when making its linear area cuts.

All conclusions require the recorded interval and integer checks to succeed with assertions enabled. These are computer-assisted enclosures under the geometric inputs and the arithmetic implementations used in the replay. They do not assert proof-assistant verification of those implementations.
