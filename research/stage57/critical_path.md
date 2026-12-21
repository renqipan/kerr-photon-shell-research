# A finite obstruction on the critical path

The [continuous order bound](order_range.md) keeps $t=\tau_{\rm edge}$ near $0.45$. The [small-$t$ expansion](small_tau.md) treats $t=c_0 n^{-p}$ for $0<p<2$. The endpoint $p=2$ admits a stronger obstruction, already at finite order.

**Proposition.** For every integer $n\ge1200$ set

$$
s=2,\quad b=2/n,\quad \kappa=b^3,\quad L=3/2,\quad
t=b^2 L^{3/2},\quad
i=i_*-\frac{b^2g(L)}{c_i},\qquad g(L)=8L-4/L^2 .
$$

This is a subcritical observer inside the critical layer, with $\nu=-g(L)/c_i\simeq-0.79273747$. Use the exact geometric return-time law $F$ of $Y=(D_t-I_e)/B_t$ and evaluate the [two Stage 46 formulas](../stage46/launch_correction.md) using the actual coefficients on this path. At just one threshold,

$$
F(1/2)=1,\qquad S(1/2)<0.804,\qquad F_+(1/2)<0.829 .
$$

The two absolute errors therefore exceed $0.196$ and $0.171$, respectively. In particular neither uniform error tends to zero on the full approach to $t=0$. These are bounds on the error of extrapolating the two formulas beyond their original compact positive parameter window. The critical-layer time distribution of the [manuscript](../../manuscript/main.tex) remains applicable.

## 1. The support endpoint

Put $X=x_e=b^2 l$, $r=1+X$, $\zeta=\kappa^2/X^3=l^{-3}$, $H=X\tau_e$, and $D=\sqrt X\,\gamma'_e$. All derivatives below hold the spin fixed. Since Boyer–Lindquist time increases on a future-directed exterior ray, $D_t\le X^{3/2}n\tau_e=2\sqrt l H$. Indeed $g^{tt}=-[(r_{\rm ray}^2+a^2)^2-a^2\Delta\sin^2\theta]/(\Sigma\Delta)<0$ there with the asymptotic time orientation. The return set has positive measure by the $x=1$ argument of the [finite inclination proof](../stage56/intervals.md). Its elementary inequalities continue to hold for $0<\kappa\le10^{-3}$ in this angular range, and one only needs divergence of the clock as $w\downarrow0$ for each finite $n$.

The [Arb calculation](critical_path.py) uses a single interval $0\le\mu=b^2\le1/600^2$. It encloses the zero of $\Theta_i(\mu l,0)/\mu$ between $1.499$ and $1.501$ by opposite endpoint signs. For the angular constant use $(\Theta_*(i)-\Theta_*(i_*))/\mu=\nu\Theta_*'(\xi)$ for $\xi$ between the angles. Use the explicit spherical impacts for the remaining terms after division by $\mu$. The visible inner root is unique since $q_x>0$ and $\ell>0$, $\ell_x<0$ on the near branch.

Write $B=q+\ell^2-a^2$, $W=(B+\sqrt{B^2+4a^2q})/2$, $V=q/W$. The period $T$ is the integral of $1/\sqrt{W+a^2V\sin^2\chi}$ from $-\pi/2$ to $\pi/2$. Let $U$ be the same integral with numerator $V\sin^2\chi$. Then

$$
0\le U\le VT,\quad
|T'|\le T(|W'|+a^2|V'|)/(2W),\quad
|U'|\le T|V'|+V T(|W'|+a^2|V'|)/(2W).
$$

Set $R=r^2+a^2$. Direct spherical evaluation gives

$$
\begin{aligned}
H&=2rRT+X[(a\ell-a^2)T+a^2U],\\
D&=\sqrt{\frac r{1+\zeta}}
 \left[T\left(1-2\zeta+\frac{X(1+\zeta)}r\right)+2X(1+\zeta)T'\right],\\
B_t&=(H-XH')/D,\qquad \delta=1/(2\sqrt l D),\qquad A=\sqrt X H/B_t .
\end{aligned}
$$

In particular the [outward bounds](results/critical_path.json) give $D>0.433$, $B_t>11.14$, $0.936<\delta<0.943$, $A<0.001$ and $\varepsilon=A d_0\sqrt{X\delta}<3\times10^{-6}$. The relative radial scale $\delta$ remains of order one even though $A$ is small.

## 2. Lower bound on the radial intercept

In the finite radial intercept of the manuscript substitute $y=Xv$. With the impacts held at their spherical values, the exact kernel difference satisfies

$$
\frac{X[K_t(r)-K_t(r+Xv)]}{v}=
\frac{R[2r+(2r-X)v]-X(2r+Xv)[2r(1-\zeta X+v)+Xv^2]}
{(1+v)^2-\zeta X}.
$$

This is continuous at zero. On either leg $Xv<29$, $R\ge2$ and $2r+29<32$. Thus the quotient is at least $(4-1024X)/(1+v)>0$. Retain only $0\le v\le V_0=4096$, which lies on both legs. The other denominator after rescaling is $2\sqrt{r(1+\zeta+v)+Xv^2/4}$. Summing the two identical lower estimates gives

$$
I_e\ge\frac{4-1024X}{\sqrt{r+XV_0/4}}
\left[\frac{2\operatorname{asinh}\sqrt\zeta}{\sqrt\zeta}
-\frac{2}{\sqrt{V_0}}\right]>7.486 .
$$

Here the elementary integral over the half-line uses $1/[(1+v)\sqrt{1+\zeta+v}]$ and the discarded tail is at most $2/\sqrt{V_0}$. Combining this with $2\sqrt l H<11.903$ yields $Y<0.397$ for **every** selected ray. No numerical ray inversion or cutoff in polar phase is involved.

For comparison, as $b\to0$ at fixed $L$ the same integral gives $I_e\to8\operatorname{asinh}\sqrt{L^{-3}}/\sqrt{L^{-3}}$ by dominated convergence. The displayed quotient is bounded above by a constant times $(1+v)^{-1}$ on the legs. The slope tends to $4\sqrt{1+L^{-3}}/(1-2L^{-3})$ when $L^3\ne2$. Its sign changes on crossing the minimum of the leading radial instability. The obstruction here occurs on the positive-slope side.

## 3. Upper bounds on the extrapolated CDFs

At $y=1/2$ the shifted threshold $r_u=y+Au+X^{3/2}P_*(u)/B_t$ is positive and below $0.502$, since $|u|\le1$ and $|P_*(u)|\le T_*<2$ by the oscillation of the polar time integrand. In the positive model, $q+\sigma\varepsilon\sqrt q\le r_u$ forces $q<z_0=0.51$. In this paragraph $q$ denotes the transported radial coordinate. Its leading density $g_0(q)=e^{-q}/\sqrt{\pi q}$ has primitive $G$. The first-order multiplier $a_1(q)=1/16+q-3q^2/4$ is centered under $g_0$, has primitive $\int_0^z a_1g_0=C(z)$ and lies in $[0,0.4]$ through $z_0$.

With $u_0=A\delta/2+2\varepsilon$ the positive normalizer is at least $1-u_0$ by $\mathbb E\sqrt q<1$ and positivity of the square term. On the retained interval the density correction $w$ satisfies $|w-\delta a_1|\le u_0$. Since the polar phase weights integrate to one,

$$
\begin{aligned}
S(1/2)&\le (1+A\delta/2)G(z_0)+\delta C(z_0)+2\varepsilon,\\
F_+(1/2)&\le\frac{G(z_0)[1+u_0+(0.4\delta+u_0)^2/4]+\delta C(z_0)}{1-u_0}.
\end{aligned}
$$

The script evaluates these bounds with interval coefficients. Run from the project root with the [pinned dependencies](../../reproducibility/requirements.txt).

~~~sh
python3.12 -B research/stage57/critical_path.py --check
~~~
