# Relative clock recentering and affine windows

This note updates the internal geometric bounds of stage 24 for the
same critical family, physical radii, width band and reference label.
The stage 24 radius-10 tail and its exponential rate are retained.

## Positive clock moment

Let $a=2+q-t_0$, $\beta=1+2q$, $\alpha=2\beta/a-t_0$ and
$S=p+H$, with $q=p/S\le t_0=p/(p+X)$. Substitute
$\lambda=u\sqrt{B/A}$ in the positive $A_v$ contribution to the
two-leg time derivative. This gives

$$
-\Lambda_{0,v}\sqrt S
\ge \frac{\alpha}{a\sqrt\beta}
\int_0^8\frac{d\lambda}{[1+\lambda^2+d\lambda^4]^{3/2}},
\qquad d=aq/\beta^2.
$$

The omitted integrand is nonnegative. On each of 128 subintervals,
$\lambda^4/(1+\lambda^2)$ increases. The factor containing $d$ is
evaluated at the right endpoint and the quadratic-reference measure
is integrated exactly using $\lambda/\sqrt{1+\lambda^2}$.
The compact triangle is covered by 528 outward boxes. The same
$S\le5R^2$ test as in stage 24 converts the minimum into a lower
$m/R$ for $-J_{0,v}$.

## Logarithmic clock comparison

Put $u=\log X$, $v=\log\delta$. Differentiating the model root
identity yields

$$
p_v=p/a,qquad
p_u/p=[X/(p+X)-H_u/(p+H)]/a .
$$

Thus $|p_u|/p\le3$, $|p_{v,u}|/p_v\le21/4$ and
$3/8\le p_{vv}/p_v\le5/4$. For the mixed bound use
$|q_u|\le(3+2)/4$, $|t_{0,u}|\le(3+1)/4$. For the pure width
bound use $|a_v|\le1/4$.

The base quartic and its width derivative are positive sums. In
particular
$A_v=p_v[16p+4(H+X)+4/(p+X)^2]$, $B_v=12p_v$.
The relative $u$ derivatives of the summands of $A$ and $B$ are at
most 6 in absolute value, and those of $A_v,B_v$ are at most $45/4$.
For example, $|H_u|\le2H$ and
$|\partial_u\log(p+X)|\le3$. The $v$ derivative of each term of
$A$ is bounded by twice its own value, as is that of $B$.
The relative $v$ derivative of each term of $A_v$ is between
$-13/8$ and $9/4$, using the displayed bounds for $p_{vv}/p_v$.
These inequalities pass to positive sums and imply

$$
|\partial_v\log(-J_{0,v})|\le5,qquad
|\partial_u\log(-J_{0,v})|\le21 .
$$

For the first, the logarithmic derivative of the positive time-slope
integrand $Q_{0,v}Q_0^{-3/2}$ lies between $-13/8-3$ and $9/4$.
For the second its absolute bound is $45/4+9<21$.
All bounds hold along the continuous label and width paths.

The old stage 24 trial and entry guards certify the full near
root graphs and keep the same-point and recentered model levels
inside $[1/2,12]$. Reuse their residual numerator
$B_r b+C_r R^4b^2$. On the fixed reference label,
division by the new $m/R$ gives $d_v=L_1 Rb+L_2R^5b^2$ for
the log-width displacement. The log-label displacement is at most
$d_u=2R^4 b^2$. At the exact root, before recentering the model,
the same-point clock error from stage 24 has the relative bound

$$
\eta_{
m loc}=D_1Rb+D_3R^3b^2,
$$

where the first term is the finite radial endpoint and sextic
derivative divided by $T_0(15/16)m/R$. The second includes the
quartic and period comparisons, and the period and initial-phase
derivative errors. The latter two have a factor $w/h\le1395b^2$.
The computation uses $R^{-2}\le32^{-2}$ on those two terms.

Replace the two old absolute recentering guards by
$\eta_{\rm loc}<1/8$. The relative clock comparison in logarithmic
form is then at most $(8/7)\eta_{\rm loc}+5d_v+21d_u$.
The cancelled screen factor has relative error
$16L_P R^2b^2<1/4$, so its absolute log error costs at most
$\frac43(16L_P R^2b^2)$. Adding the width displacement gives the
density log error

$$
L=6d_v+21d_u+\tfrac87\eta_{\rm loc}+\tfrac43(16L_P R^2b^2).
$$

Exponentiation gives a relative density error at most $e^L-1$.
In particular the same $e^L-1$ also bounds the relative clock
error required for the source composition. The two-slope division
in the stage 24 estimate no longer occurs in the width-recentering
term.

## Effective thresholds

The search tests three fixed core-to-tail ratios, 61 initial tail
radii in fifths and a grid in the initial log spin covering $12\le y_0\le26$ in
steps of 0.05. Each reported
row certifies the label inclusion inequalities and the complete
stage 24 support guards other than the two replaced clock guards.
With $y=\log(1/b)$, extend the window by
$r(y)=r_0+(y-y_0)/c_{\rm tail}$, $R(y)=\alpha r(y)$.
The initial tail argument $c_{\rm tail}r_0>10$ proves that every
guard decreases and every absorbed error monomial $R^p b^{q-1/2}$
decreases. The largest such ratio is $p/(q-1/2)<10$.
The inclusion inequalities increase with $r$. For $e^L-1$, use
the monotonicity of $(e^L-1)/L$ and of the absorbed $L$.

The geometric, midpoint and original-functional errors are all
bounded after integration by $2(e^L-1)$ plus the positive shell
tail, in units of the leading coefficient. This deliberately
keeps the factor two for all three reported observables. The fixed-far
amplitude $4\times10^{-101}$ is retained separately.
The search only certifies its feasible rows.
[Window certificate](results/geometric_window.json)
