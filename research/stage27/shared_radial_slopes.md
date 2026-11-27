# Shared relative bounds for radial clock and azimuth slopes

Use the stage 26 critical family, core, positive turning branch,
finite radial endpoints and physical width band. Set
$b=\kappa^{1/3}$, $e=b^2R^2\le2^{-20}$ and $r=1+x$ with $x=b^2X$.
The model quartic is $Q=A+Bu^2+4u^4$ and its azimuth weight is
$H_0=2/(X+p+u^2)$. In this note $H=X+X^{-2}$ is the model
orbital scale. Partial width derivatives are with respect to
$v=\log\delta$. The physical derivative is taken at fixed fold label,
and the model derivative at fixed $X$ before recentering. The
[stage 26 proof](../stage26/phase_and_clock.md) supplies $p_v\ge p/2$,
$p<40$, $S\le3e$ and relative turning-root control.

## Control by positive slope moments

The positive coefficient $A=4p(p+H)a_m$ has $A_v/A=2\beta_m/a_m^2-t_0/a_m$.
The numerator of its margin above $1/2$ is
$2q-q^2/2+t_0^2/2\ge0$. Thus $A\le2A_v$.
The stage 22 difference certificate bounds
$|(A_b)_v-A_v|$ by $939\cdot3 e A\le5634e A_v$.
Its zeroth-order bounds give
$|Q_b^{(4)}-Q|\le1536eQ$.

The coefficient of $u^2$ has the exact expression

$$
B_b=12rP+4rH+b^2\{6P^2-\delta\sqrt r(x+4)\}-b^6\delta^2,
$$

where $P$ is the scaled physical turning displacement. Because
$\delta=p^2(p+H)/(p+X)$, we have $\delta/p\le H+p$,
$\delta/H\le41p$ and $\delta/p\le(2+40/32^2)R^2$.
Stage 19 bounds $|\partial_v\log X|<0.436 b^2\delta/H$, hence
$|X_v|\le18 e p$. In the turning-root derivative, the fixed-$X$
difference costs $208Sp$. Label drift adds at most
$8P\cdot18b^2p$. With $P/p\le1+192e$ their sum is below $630ep$.
Use $|P_v|\le3P$ to bound the remaining terms in $(B_b)_v$.
The displayed expression then gives
$|(B_b)_v-B_v|\le1400e B_v$ with $B_v=12p_v$.
Also $C_b=4(1+x+b^2P)$, so $|(C_b)_v|\le4e$.

For the weight $F=1$ or $F=H_0$, integration by parts gives

$$
\frac{d}{du}\left(\frac{u}{\sqrt Q}\right)
=\frac{A-4u^4}{Q^{3/2}},\qquad
\int_0^L F\,4u^4Q^{-3/2}\,du
\le \int_0^L F A Q^{-3/2}\,du.
$$

The boundary at $L$ is nonnegative and $F$ is nonincreasing.
The estimate holds also as $L\to\infty$. It transfers the
quartic $u^4$ error to the positive $A_v$ moment for both
radial kernels. In particular,

$$
\int_0^L F |(Q_b^{(4)})_v-Q_v|Q^{-3/2}\,du
\le5636e\int_0^L F Q_v Q^{-3/2}\,du.
$$

Replacing the inverse power costs at most
$\frac32(1536)(1-1536e)^{-5/2}e$ in its own relative norm.
The two resulting constants sum to less than 8100 when the
error moment is multiplied by $(1-1536e)^{-3/2}$. For the clock,
adding the same $b^2u^6$ to both base quartics before the
comparison preserves the inequalities against the positive
model slope. The fixed-coefficient sextic and endpoints then
use the stage 26 additive derivative bound $12b^2R$.

## Azimuth weight and angular contribution

Write the physical weight as $H_b=(2/U)K_b$ with
$U=X+P+u^2$ and $K_b$ the two-horizon factor. The bounds
$|U_v-p_v|\le650ep\le1300ep_v$ and
$|U/U_0-1|\le192e$ sharpen its first derivative comparison.
In the numerator of $K_b$, the derivative of
$L=-X^2+2/X+\delta\sqrt{1+x}(1-x/2)$ satisfies
$|L_v|\le1.001\delta\le2.06R^2p$.
Use the inherited $|K_b-1|\le28e$ and the denominator
$1-b^2/U^2\ge1-e$ to obtain
$|(K_b)_v|\le32e p_v/U$ and
$|(H_b)_v-(H_0)_v|\le1770e(-H_{0,v})$.
The first term of the phase slope, proportional to
$-H_{0,v}Q^{-1/2}$, has a relative perturbation below $2600e$.
For the other term use the weighted slope moment above and
$|H_b/H_0-1|\le300e$. Its relative error is below $8500e$.
Both model contributions are positive, so their sum has
relative error below $8500e$ from the quartic comparison.
The separate weighted sextic and moving-endpoint charge from
stage 26 contributes $100R^3b^2/M_\Phi$.

The explicit polar endpoint derivative at fixed orbital
constants is below 6 per unit $t$. This follows from the
positive polar amplitude factor on
$a\in[0.99,1]$, $\ell\in[1.99,2.01]$, $q_{\rm Carter}\in[2.99,3.01]$.
Charge this term directly in speed using
$\omega\ge m_\Phi/(12R^3b^2)$. The remaining orbital angular
contribution retains the proven width-scale factor $e$.
Its normalized fixed-$v$ cost before recentering is bounded
by $7\cdot10^9R^5b^4/m_\Phi$ relative to the model phase slope.

## Clock conversion and growing windows

The clock charges 8100 times $e$ for the quartic slope and
uses the period value error relative to that slope. Its
period and polar phase derivative terms use $w/h\le1395b^2$
and the model clock slope lower $m/R$. Thus the local clock
relative error has form $K_e e+K_a Rb^2$. Its log error
after recentering is bounded by $(8/7)(K_e e+K_a Rb^2)+5d_v+21d_\xi$.
The density includes the width displacement $d_v$ and screen
term separately. The source-speed denominator uses the clock
error alone.

Use the same polar edge integral, occupation, periodic primitive
and tail from stage 26. The window scan tests four core-to-tail
ratios, including 1.59, and initial log spins spaced by 0.025.
The old support guards are retained. Along each accepted affine
window the normalized error monomials again have $p/(q-1/2)<10$
for terms $R^p b^q$. The exponential and positive-denominator
factors decrease as in the stage 26 proof. The existing
radius-10 tail and its rate remain valid. The numerical scan
certifies its finite set of feasible starting windows.

[Constants, allocations and thresholds](results/relative_speed.json)
