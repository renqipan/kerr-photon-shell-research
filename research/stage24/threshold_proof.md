# Tail, clock and affine-window improvements to the geometric threshold

This proof changes the geometric comparison constants and window
selection, not the source-weighted error theorem. The physical shell,
common fold reference, geometric coefficient and finite radii are those
of stage23. External review is deferred in this round.

## 1. The radius64 restriction and the rate loss

The original tail certificate used $n-1\ge n/2$. On the actual domain
$\kappa\le10^{-9}$ and $nb\ge1$, $b=\kappa^{1/3}\le10^{-3}$, hence
$n\ge1000$ and

$$
n-1\ge\frac{999}{1000}n.
$$

The exact same physical root graph gives
$\Lambda\sqrt h\le C+L\log(h^2/w)$. Combining the sharper event-order
lower bound with this inequality yields

$$
w\le h^2 A\exp(-c\,n\sqrt h),\qquad
c=\frac{999T_{\min}}{1000L}.
$$

The certified rate exceeds2.2653544452, approximately1.998 times the
old rate1.1338110441. The entire root graph, local negative event
moments and screen/phase bounds are recalculated at minimum radius10.
In particular the necessary relative width is small enough there for
all local assumptions, including the positive physical event slope.
The resulting absolute area-plus-midpoint tail remains

$$
\mathcal E_{\rm tail}\le K_T b^6e^{-cr}P_5(cr),\qquad r\ge10.
$$

Area and isolated midpoint mass each have half the upper. The cap and
azimuth-average weights are bounded by the geometric mass. The default
power threshold printed by the tail component corresponds only to
$r=y/c$; it is not a restriction of this absolute tail inequality.
The affine selection below verifies its own complete domain.

For diagnosis, the unchanged old-rate code also passes at radius20,
and fails its specific small-width test at16. Thus64 was not a
necessary lower radius even before changing the rate. These scans do
not themselves establish a new full-shell threshold.

## 2. A positive leading clock moment

The earlier clock denominator used a very conservative interval moment.
For the leading quartic, set $S=p+H$, $q=p/S$, $t=p/(p+X)$ and

$$
a=2+q-t,\quad B_*=1+2q,\quad R_p=1/a,\quad
\alpha=2B_*R_p-t.
$$

Then $A=4pSa$, $B=4SB_*$, $A_v=4pS\alpha$ and $B_v>0$.
Let $U=(A/4)^{1/4}$ and $e=\sqrt{a q}/B_*$. On $0\le u\le U$,
$A+Bu^2+4u^4\le(1+e)(A+Bu^2)$. The positive $A_v$ moment gives

$$
-\Lambda_{0,v}\sqrt S
\ge\frac{\alpha}{a\sqrt{B_*}(1+e)^2}.
$$

The whole triangle $0\le q\le t\le1$ is covered by528 interval boxes.
All right-hand denominators and numerators are strictly positive.
On the enlarged label window $X\in[1/(2R),2R^2]$ and
$J_0\in[1/2,12]$, the model root upper $p\le U_0$ gives
$S\le4R^2+1+U_0\le5R^2$ for $R\ge32$. Consequently

$$
-J_{0,v}\ge m_0/R,\qquad m_0\ge0.0764107542855.
$$

This improves the previous clock prefactor by more than401.59.
It is a model clock estimate, not a source-azimuth speed estimate or
an assertion about every physical branch.

## 3. Continuous comparison constants for $R\ge32$

The stage23 root/density argument needs only value and first clock
slope comparisons. Its positive polynomial domination is recalculated
with $1/R\le1/32$ and the stronger model clock. The potential residual
is still bounded by $16R^4b^2$. The scale maximum satisfies
$\max(2R^2+4\sqrt{1395},1395,1)\le3R^2$;
one does not need the stronger, unnecessary condition $1395<R^2$.

The result is

$$
|\rho_\kappa/(b^6a_0)-1|
\le K_1R^2b+K_2R^6b^2,
$$

with $K_1\le97504.254$ and $K_2\le2004924.615$.
All physical entry, model-root, period, screen and clock guards are
recorded in the continuous certificate. This does not extend the
optional absolute C3 inverse table from its original $R\ge64$ domain;
that extension is not needed for the geometric theorem.

## 4. Smaller core and affine growth

Let the physical tail radius be $r$, and choose core radius
$R=(8/5)r$ rather than $4r$. The fixed core is still
$Z^2\le g(R^2/2)-C_i$. On each reported row the two strict margins

$$
g(R^2/2)-C_i>14+10r^2,\qquad
g(R^2/2)-2C_i>g(r^2)
$$

are certified. They increase with $r$. Therefore every omitted physical
root is in the charged tail and the missing model mass lies in the
same model tail, exactly as in the stage23 support/Fatou proof.

For a selected threshold $y_0=\log(1/b_0)$ and tail radius $r_0$,
set $h=cr_0-y_0$ and

$$
r(y)=\frac{y+h}{c},\qquad R(y)=\frac85r(y),\qquad y\ge y_0.
$$

Every common guard is a positive monomial in $R$ and $b$. It decreases
for the entire domain once $cr_0>p/q$ for its powers $R^pb^q$.
The absorbed window and tail amplitudes also decrease: their logarithmic
derivatives are bounded by $2/(y+h)-1/2$,
$6/(y+h)-3/2$ and $5/(y+h)-1/2$. Each is negative on every reported row.
Endpoint interval checks thus prove the full continuous domain.

The grid search over integer $r_0$ and quarter-integer $y_0$ selects
verified tradeoffs, not a global optimum. For each row,

$$
\left|G_\kappa/(\kappa^2 C)-1\right|,\quad
\left|M_\kappa/(\kappa^2 C)-1\right|,\quad
\mathcal E_\kappa/(\kappa^2 C)\le A\kappa^{1/6}.
$$

The certified rows are:

| Relative upper allowed at threshold | $A$ | Printed lower $\kappa$ threshold |
|---:|---:|---:|
|25 percent|7175|$4.3596100000\times10^{-28}$|
|10 percent|5135|$4.5949951339\times10^{-29}$|
|1 percent|1593|$2.5414199895\times10^{-32}$|

The first threshold is more than $10^{67}$ times the stage23 one,
while the amplitude is also smaller. The rows remain far from the
practical benchmark $\kappa=10^{-3}$. A threshold alone is not an
accuracy claim: each row reports its amplitude, exponent and verified
relative upper together.

The geometric area, midpoint and original functional are the quantities
in this table. A finite circular-cap source error must additionally
control the exact azimuth and polar selector. Its qualitative leading
coefficient is established separately in source_limit.md; its global
explicit power-rate constants remain open.
