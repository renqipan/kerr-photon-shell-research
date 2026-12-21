# Continuous inclination and strict monotonicity intervals for a fixed cap

For fixed spin and a fixed polar order write $f(\nu)=G_{\rm cap}/G$ on the project band $q_c\ge0$, $0<w\le0.01$. The source is the equatorial cap of angular radius $0.4$ at longitude zero on the sphere at $10M$. The observer at $30M$ has $i=i_*+\epsilon\nu$, $\epsilon=\kappa^{2/3}$. The angular integral includes both polar signs. No averaging over cap center, order or inclination is used.

**Theorem.** For $(n,\kappa)=(20,10^{-3})$ and $(93,8/93^3)$ on $-16\le\nu\le1/2$, the exact fraction is absolutely continuous. There is a finite partition into intervals on whose interiors $f$ is constant or continuously differentiable with a strictly signed derivative. Each strict branch is strictly monotone up to its endpoints. The partition can depend on the spin and the order.

A quantitative version localizes strict branches. Let $[a,b]$ lie in the stated range and let $\sigma\in\{-1,1\}$ and $c\ge0$ satisfy

$$
\sigma[f(b)-f(a)]>c(b-a).
$$

Define the tilted function $H(v)=\sigma f(v)-c(v-a)$. For **every** level $y\in(H(a),H(b))$ set

$$
u_y=\max\{v\in[a,b]:H(v)=y\}.
$$

There exists $d_y>u_y$ such that on the entire interval $[u_y,d_y]$ one has

$$
\sigma[f(v_2)-f(v_1)]>c(v_2-v_1),\qquad u_y\le v_1<v_2\le d_y.
$$

Moreover $\sigma f'(v)>c$ on $(u_y,d_y)$. The interval can be extended to the left of $u_y$ as well except for finitely many levels. Thus the theorem gives a continuous branch through each specified last passage, with a slope bound per unit inclination in radians of $c/\epsilon$. The endpoints use the actual level sets of $f$. The proof does not give a numerical lower bound on the length of a branch or identify every stationary point.

## 1. A common compact domain for the exact order

Use $M=E=1$ and the [normal band](../stage29/conventions.md), with $x=r_c-1$, $r=1+x$, and

$$
\begin{aligned}
a_{\rm K}&=\sqrt{1-\kappa^2},\qquad
\ell=\frac{2-x^2+\kappa^2+2\kappa^2/x+w\sqrt r(2-x)/2}{a_{\rm K}},\\
q_c&=\frac{r^3(3-x-4\kappa^2/x^2)}{a_{\rm K}^2},\qquad
q=q_c\left(1+\frac{wx}{2r^{3/2}}\right)^2,\qquad
\Theta_i=q+a_{\rm K}^2\cos^2 i-\ell^2\cot^2 i .
\end{aligned}
$$

On the stated inclinations $\sin i>0.60$, $\cos i>0.65$ and $0.8<\cot^2 i<2$. At $x=2\kappa$ we have $q<2.02$ and $\ell>1.99$, giving $\Theta_i<0$. Up to $x=1$ the physical branch has $q_x>0$, $\ell_x<0$, $\ell\ge1$. This follows by differentiation, since the derivatives of $q_c$ and of the width multiplier are positive below $2$. On $[1,2]$ one has $q>15$, $|\ell|<2.03$, and $\Theta_i>0$. Above $2$ the two factors of $q$ decrease on the physical branch, $\ell<-1.99$ decreases, and $\Theta_i<0$ by the outer zero of $q_c$. Indeed at that zero the nonpositive term $-\ell^2\cot^2 i$ has magnitude above $1.99^2\cdot0.8$. There are exactly two simple screen endpoints $\alpha(i,w),\beta(i,w)$, with $2\kappa<\alpha<1<2<\beta<3$. All visible rays have $q>0.30$. Outside the middle interval this follows from $|\ell|\ge1$ and $q\ge \cos^2 i(1/\sin^2 i-1)$.

The [global scattering estimate](../stage6/全域显式常数与有限参数误差.md) places the simple exterior turn at displacement $0<\rho<4\sqrt w$ above $r$. At fixed positive $w$ the Mino time $\Lambda$ and separated radial rotation are analytic locally. With $y$ the displacement from $r$, for $4\sqrt w\le y\le1$ the quartic is positive and bounded above by $100y^2$. Its four positive upper charges are $y^4$, $16y^3$, $64y^2$ and $2w^2$, since the linear coefficient is negative. Thus the two legs give

$$
\Lambda\ge \tfrac15\log(1/(4\sqrt w)).
$$

The angular half-period $T=2K(-a_{\rm K}^2V/W)/\sqrt W$ uses $V=u_+\le1$, $W=q/V\ge q$, so $T\le\pi/\sqrt q<6$. A ray with order $n\le93$ requires $\Lambda<(n+1)T<564$ up to null endpoints. In particular the selected domain is empty at $w\le2^{-10000}$. The very small cutoff is solely an existence device. No numerical quadrature down to that scale is required.

The denominator is strictly positive for every inclination. At $x=1$, $w=0.01$ the shifted quartic changes from negative at $y=0.10$ to positive at $0.20$. At its outer zero the linear and quadratic coefficients in displacement from that zero exceed 1 and 7 respectively, with positive remaining coefficients. Thus $\Lambda<4\operatorname{asinh}\sqrt{210}/\sqrt7<6$. Here $q<17$ and $|\ell|<1.02$, so $T\ge\pi/\sqrt{q+\ell^2+a_{\rm K}^2}>0.6$ by the [angular bound](../stage11/tail_budgets.py). On the line $x=1$ the continuous unwrapped event coordinate differs from $\Lambda/T$ by at most one and reaches arbitrarily large values as $w$ tends to zero. It passes through the interior of each required order bin, giving a nonempty open sky patch.

## 2. A regular source map and null boundaries

Use $x=\alpha+(\beta-\alpha)\sin^2 u$, $0\le u\le\pi/2$. The ratio $\Theta_i/[(x-\alpha)(\beta-x)]$ extends analytically and stays strictly positive by endpoint simplicity. Consequently both the signed polar velocity and the transformed solid-angle density extend analytically across the edges on each sign chart. In the latter expression $\mathrm dx/\sqrt{\Theta_i}$ has lost its square-root singularities. The [sky formula](../stage34/reference.py) has positive radial radicand at $30M$. The impact determinant has magnitude

$$
\frac{8r^{3/2}(x+\kappa^2/x^2)}{a_{\rm K}x}
\left(1+\frac{wx}{2r^{3/2}}\right)
\left(1+\frac{3wx}{8(x+\kappa^2/x^2)\sqrt r}\right)>0 .
$$

One can remove the coordinate singularity at $\ell=0$ without any bound on the integer longitude winding. In a rotating frame remove the separated radial rotation $\int a_{\rm K}(2r_{\rm ray}-a_{\rm K}\ell)\,\mathrm d\lambda/\Delta$ accumulated on the two legs. The remaining polar motion is a unit vector $U$ with azimuthal rate $\ell/(1-z^2)$, $z=U\cdot e_z$. With primes in Mino time it satisfies

$$
U''=a_{\rm K}^2 z e_z-(q+\ell^2+2a_{\rm K}^2z^2)U,\qquad
U(0)=(\sin i,0,\cos i),\qquad
U'(0)=\pm\sqrt{\Theta_i}(\cos i,0,-\sin i)+(0,\ell/\sin i,0).
$$

Indeed the angular energy gives $|U'|^2=q+\ell^2+a_{\rm K}^2z^2$. The displayed equation preserves the sphere and the axial momentum and agrees with the separated equations away from the poles. This polynomial flow continues analytically through them. Rotating $U(\Lambda)$ back by the removed angle gives the emission unit vector $U_s$. Both finite radial integrals are analytic by using $r_{\rm ray}=r_t+(R-r_t)t^2$ on each leg and cancelling the simple turning factor. Finite-time analytic dependence of the angular flow applies on this compact positive-width domain. It is essential here that the spin and order are finite.

The only interior order transitions occur at $z'(\Lambda)=0$ as the initial velocity is nonzero and every turning zero is simple. In fact $z'^2=q+(a_{\rm K}^2-q-\ell^2)z^2-a_{\rm K}^2z^4$, with a simple positive root in $z^2$ for $q>0$. The cap boundary is $U_s\cdot e_x=\cos(0.4)$. On a fixed sign and inclination the visible interior in $(u,w)$ is connected. Neither of the two analytic boundary equations holds identically. At $x=1$ the unwrapped phase crosses both turn and equator values repeatedly. At a turn $|z|=\sqrt V\ge\cos i>\sin(0.4)$, so the cap boundary equality is impossible. At an equator $z'\ne0$. The exactly axial cases $\ell=0$ alone have zero area, and the vector formula gives the needed continuation there.

Each analytic boundary therefore has zero area by the [real analytic zero-set theorem](https://arxiv.org/abs/1512.07276). Dominated convergence on the common rectangle proves continuity of both areas, even when a boundary is tangent to a ray family. By positivity and compactness the denominator has a positive minimum.

## 3. From continuity to finite monotone branches

Use globally subanalytic sets, equivalently sets definable by restricted analytic functions over the real field. The preceding maps on the compact domain have finite covers by restrictions of analytic functions to boxes. The implicit endpoints and simple turn are analytic on such boxes. For the polar flow include a time parameter $t\in[0,1]$ with evaluation at $t\Lambda$. Its domain is compact, and no global assertion about definability of solutions of polynomial differential equations is needed. The event of exactly $n$ turns is a finite quantified condition on this restricted analytic function. It requires $n$ ordered zeros in $0<t\le1$ and the absence of $n+1$ such zeros. The sign-chart boundaries can be set to zero in the integral. The cap condition uses a single scalar inequality. This proves global subanalyticity of both integrands after zero extension.

By [Cluckers and Miller, Theorem 1.3](https://arxiv.org/pdf/0911.4373#page=3) their parameter integrals are constructible functions, generated by globally subanalytic functions and logarithms of positive such functions. The positive-denominator quotient is definable in $\mathbb R_{\rm an,exp}$. By [van den Dries and Miller, Sec. 4.1](https://people.math.osu.edu/miller.1987/newg.pdf#page=12) there are finitely many $C^1$ pieces, each constant or strictly monotone. Further partition at the zeros of the definable derivative. Its zero set is a finite union of points and intervals, and intervals of zeros give constant pieces. Continuity passes the strict inequalities to the endpoints of each nonconstant piece. On each such interval the integral of $|f'|$ equals the absolute endpoint difference by exhaustion from within. Gluing the finite collection gives absolute continuity on the whole range.

Apply the same reasoning to $H$. Continuity gives the last passage $u_y$ in the open gap. Immediately to its right $H>y$ and the first adjacent piece must be increasing. Stop at the first partition point to its right or earlier. This proves the slope assertion and the strict secant inequality including the left endpoint. Outside the finite image of the partition points and constant pieces, $u_y$ lies in the interior of a positive-derivative piece. This gives the two-sided statement. Equivalently the last-passage map itself is strictly increasing in $y$, with at most finitely many discontinuities. This supplies nonzero continuous intervals of increase without differentiating a discontinuous mask under the integral sign.

[Certified level choices and test of global monotonicity](contrasts.md)

## Independent angular check

The [flow regression](check_flow.py) integrates the three Cartesian components and their velocities using a numerical ODE solver. It counts zeros of the vertical velocity and applies the separated radial rotation to the resulting emission vector. We compare it with the [Stage 34 separated solution](../stage34/reference.py) on 22 paths at the two orders, including both signs at $Z=1.125$. Each width is halfway between the grazing-latitude widths. All turn counts agree, and the largest difference in emission vector norm was below $1.56\times10^{-10}$. The calculation shares the radial solver and initial impacts. It independently checks the angular convention.

A separate meridional test sets $\ell=0$ and compares the vector solution with the continuous lift $\theta'=-\sqrt{q+a^2\cos^2\theta}$ through five pole passages. The terminal difference was below $4\times10^{-13}$. These are [numerical diagnostics](results/flow.json), separate from the analytic regularity argument. Run from the repository root with the [pinned environment](../../reproducibility/requirements.txt).

~~~sh
python3.12 -B research/stage56/check_flow.py --check
~~~
