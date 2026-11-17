# A uniform full-shell geometric single-order remainder

This proof uses the repository's physical photon-shell model, including
$\eta_c\ge0$, $0<w\le0.01$, source radius 10 and observer radius 30.
It concerns geometric solid angle and the original midpoint functional.
It does not assert an asymptotic leading coefficient for a source-weighted
flux or a finite circular-cap source. External mathematical review is
still pending; the result below is the internally audited research claim.

## Statement and reference convention

Set $b=\kappa^{1/3}$, $\epsilon=b^2$, $s=nb$, and
$i=i_*+\epsilon\nu$, $|\nu|\le1$, $1\le s\le6$, with integer $n$.
The reference label on the near branch is the physical polar-fold label
$Z=\sqrt{\Theta}/b$. All physical branches are pushed into this common
label with positive absolute Jacobians, root summation and zero extension.
Write the full geometric density as $\rho_\kappa(Z,t)$, $0\le t\le1$.
Define

$$
G_\kappa=\int\rho_\kappa\,dZ\,dt,\qquad
M_\kappa=\int\rho_\kappa(Z,1/2)\,dZ,
$$

$$
\mathcal E_\kappa=
\int\left|\frac{\rho_\kappa(Z,t)+\rho_\kappa(Z,1-t)}2
-\rho_\kappa(Z,1/2)\right|\,dZ\,dt.
$$

The model $X_0$ is the unique positive solution of
$g(X_0)+C_i\nu=Z^2$, $g(X)=8X-4/X^2$. Its width satisfies
$J_0(X_0,\delta_s)=s$, and its single-sign density is
$a_0=P_*\delta_s/(-J_{0,v})$. Thus

$$
C(s,\nu)=2\int_0^\infty a_0(Z,s,\nu)\,dZ
\ge C_{\min}>2.407306654231\times10^{-11}.
$$

The two polar signs have the same leading density. No phase-dependent
change of reference label is made in the absolute functional.

**Theorem.** With $A=2605571$ and the printed lower threshold
$\kappa_0=2.8687126243\times10^{-95}$, uniformly on this family,

$$
\left|\frac{G_\kappa}{\kappa^2C(s,\nu)}-1\right|,quad
\left|\frac{M_\kappa}{\kappa^2C(s,\nu)}-1\right|,quad
\frac{\mathcal E_\kappa}{\kappa^2C(s,\nu)}
\ \le A\kappa^{1/6},\qquad 0<\kappa\le\kappa_0.
$$

The result is effective but its threshold is extremely conservative.
It supplies an integrated finite-parameter expansion of the geometric
coefficient $G_\kappa/\kappa^2$ and of the isolated midpoint coefficient.
It gives no practical-spin guarantee at the finite benchmark
$\kappa=10^{-3}$ and no source-weighted relative expansion.

## 1. A common domain for every window radius

For $R\ge64$ write $Q_0=2R^2+4\sqrt{D_0}$,
$D_0=989157765$. Retaining the coarse entry condition
$b^2Q_0\le2^{-20}$, stage22 bootstraps every actual event with
$X=x/b^2\in[R^{-1},R^2]$ to $w\le Db^4$, $D=1395$.
The period enclosure used at $R=64$ remains valid for all larger $R$:
the coarse entry upper bound decreases, so the entire angular state
cube is contained in the original one. Consequently
$Q=2R^2+4\sqrt D\le3R^2$ and
$\Delta=\max(S,w/h,|i-i_*|)\le3R^2b^2$.

Collecting the exact potential gives, for arbitrary trial widths
$0<\delta\le D$ as well as actual event widths,

$$
|\Theta_\kappa/b^2-g(X)-C_i\nu|\le16R^4b^2.
$$

To verify the constant continuously rather than at three window radii,
put $e=b^2R^2\le2^{-20}$ and $h_R=1/R\le1/64$.
The collected potential terms divided by $R^4$ have a positive
majorant 9.464477, smaller than16; the code records each term.
Its reciprocal bounds use $1/X\le R$, not a sampled minimum of $X$.
The label shift is at most $2R^4b^2$.

The same mixed coefficient/time inputs as stage22 now give, on the
complete common domain, explicit constants independent of $R$:

$$
|\log(\delta_\kappa/\delta_0)|\le L_1Rb+L_2R^5b^2,
$$

$$
|-bE_v-(-J_{0,v})|\le B_sRb+C_sR^5b^2,
$$

$$
|\rho_\kappa/(b^6a_0)-1|
\le K_1R^2b+K_2R^6b^2=:\varepsilon_W(R,b)
$$

at existing near roots, separately for each sign. These are obtained
by positive polynomial domination of the stage22 formulas. The model
clock denominator is bounded below by $m_0/R$, where

$$
m_0=\frac2{T_0\,124^{3/2}\sqrt{2+U}}>0.
$$

The source-azimuth phase slope is not used in this denominator.
All constants and guards are in [the certificate](results/polynomial_closure.json).

## 2. Full-phase existence, exactly one near root per sign

Define a phase-independent core

$$
0\le Z\le Z_c(R),\qquad
Z_c(R)^2=g(R^2/2)-C_i.
$$

For every $|\nu|\le1$, the leading label lies in
$2/R<X_0\le R^2/2$. The lower margin follows from
$g(2/R)+C_i=16/R-R^2+C_i<0$. For every trial
$0<\delta\le D$, compare the finite potential at $X_0/2$ and $2X_0$.
Since $g_{\log X}\ge8$ and $16R^4b^2<8\log2$, its signs bracket
$Z^2$. The near-branch derivative is positive throughout this small
physical cube. Therefore there is a unique physical label
$X_\kappa(Z,\delta)$ in $[1/R,R^2]$ for every such trial width.
The exact radial turning branch exists there by the inherited global
physical root comparison. Both finite integration endpoints stay away
from the turning point.

For each $Z$, consider the two model trial levels
$J_0(X_0,\delta_\pm)=s\pm1/4$. They exist uniquely since
$-J_{0,v}>0$, with time ranging from infinity to zero as width grows.
They lie in $[1/2,12]$ and satisfy the inherited necessary model width
bound smaller than 1395. The normalized finite event equation is

$$
F_\pm(Z,v,t)
=b\left[\Lambda/T+q_\pm-n-\mathbf1_{\pm=+}+1/2-t\right]=0.
$$

Here $q_-\in[0,1/2]$ and $q_+\in[1/2,1]$, so the bounded
integer/initial-phase offset changes the scaled radial time by at most
$b$. The finite-time, period and label-shift comparisons are valid
at these trial widths without assuming a root exists. Their combined
error is bounded by

$$
B_rb+C_rR^4b^2<1/8.
$$

Thus the smaller width, with model time $s+1/4$, has strictly positive
$F_\pm$ and the larger width has strictly negative $F_\pm$, for
**every** $t\in[0,1]$ and either sign. The intermediate value theorem
gives at least one event root, including both phase endpoints and the
isolated midpoint.

To prove uniqueness, every possible root in the near window first
obeys the global tube $D_0$ and hence its local bootstrap $D$. At
every such root, the stage21 positive radial moment and angular-error
estimate give

$$
-bE_v\ge\frac{m_{\rm phys}}R>0,
\qquad m_{\rm phys}=\frac{c_r}{2T_h\sqrt3}.
$$

The extra guard is $D C_E b^2R<m_{\rm phys}$. This estimate is
available before the leading root comparison. Every zero is therefore
transverse and crosses downwards. A continuous differentiable scalar
function cannot have two downward transverse zeros and no intervening
upward or nontransverse zero. Hence there is exactly one root per sign
and phase in the near window. The implicit function theorem gives
smooth root graphs on the entire closed core, with one-sided endpoint
derivatives. At $Z=0$ the cancelled fold formulas, with polar amplitude
$bZH$, provide the smooth extension. This proves the required complete
near-root support and count correspondence, rather than assuming it
from a numerical scan.

There can be additional outer-branch roots at these same labels.
They are retained in the residual density and charged by the full
physical tail. The assertion of exactly one root refers to each
**near branch**, not all branches of the shell.

## 3. Boundary trace and physical complement

Set $r=R/4$. The exact potential estimate
$\Theta/b^2\le14+10X$ shows that every visible event with $X\le r^2$
has $Z<Z_c(R)$; the margin follows from
$Z_c(R)^2>14+10r^2$. Events below $X=1/R$ are invisible by the
stage21 inner exclusion. Thus every event not represented by the
complete near core lies in $x\ge b^2r^2$ (or a fixed-far physical
branch, already part of that complement).

The core cutoff is a fixed $Z$ interval, independent of phase and
sign. Root graphs remain inside the physical label and width domains.
There is no moving support edge inside the core and no new midpoint
boundary atom. The boundary $Z=Z_c$ is a measure-zero label slice.
All residual components, including turning branches, are nonnegative;
their original absolute functional is charged by

$$
\mathcal E(\rho_{\rm res})\le G_{\rm res}+M_{\rm res}.
$$

These masses include all boundary traces and all physical branches.
Their evaluation may use ordinary or fold auxiliary charts by coarea,
whereas the absolute functional keeps its original reference label.
The full stage21 intermediate and fixed-far tail bounds apply to them.
No inverse source-azimuth velocity is introduced.

## 4. The same model coefficient tail

For fixed $r\ge64$, take $b_j\downarrow0$ and integers $n_j$ with
$s_j=n_jb_j\in[1,6]$, $s_j\to s$. At $s=1$ use ceilings and at
$s=6$ use floors. For each fixed model label, choose a sufficiently
large fixed window. The support result and local comparison above
give pointwise convergence of both near-root densities to $a_0$,
including at $t=1/2$. The model root is continuous in $s$ by its
strict clock denominator.

On the model set $X_0>r^2$, the physical labels eventually obey
$x_j/b_j^2>r^2$. The physical tail density is nonnegative and contains
these near roots. Fatou's lemma therefore gives

$$
C_{\{X_0>r^2\}}
\le\frac{K_T}2 e^{-cr}P_5(cr),
\qquad P_5(y)=120+120y+60y^2+20y^3+5y^4+y^5.
$$

The fixed-far mass divided by $b_j^6$ tends to zero by the explicit
far exponential bound. The level boundary has zero $Z$ measure since
$g$ is strictly increasing and $a_0$ is finite there. The same
argument can be applied to fixed-phase traces; in the model they
equal the phase-integrated mass. This establishes integrability and
the required model tail from the **same** coefficient convention,
without presupposing the desired integrated expansion. Uniform tail
bounds and compact continuity also give continuity of $C(s,\nu)$.

Since $Z>Z_c(R)$ implies $X_0>r^2$, this tail controls the model
mass missing from the core. The physical area tail and midpoint tail
each have the same half-budget; their sum controls the original
functional. The inherited positive lower bound $C_{\min}$ turns
these absolute tails into uniform relative bounds.

## 5. Integration and explicit power absorption

On the complete core, integrate the per-sign density bound to obtain
an error at most $\varepsilon_W b^6 C$ for area and for midpoint
mass. The model density is independent of phase, so its original
midpoint deviation is zero. The triangle inequality bounds the core
original functional by $2\varepsilon_W b^6C$.

Combining core and tails yields

$$
\left|G_\kappa/(b^6C)-1\right|,
\left|M_\kappa/(b^6C)-1\right|
\le\varepsilon_W+A_T\kappa^{1/6},
$$

$$
\mathcal E_\kappa/(b^6C)
\le2\varepsilon_W+A_T\kappa^{1/6}.
$$

Choose $y=\log(1/b)$, $r=y/c$, $R=4y/c$. The stage21 threshold
has $y\ge y_0=c\,64>12$. Every domain guard is a sum of positive
terms $C R^p b^q$. Since $y_0>p/q$ for each term, all guards
decrease on the entire domain and reduce to interval endpoint checks.
There is no extrapolation from three tested radii.

The extra relative power amplitude is the supremum of

$$
K_1(4/c)^2 y^2e^{-y/2}
+K_2(4/c)^6 y^6e^{-3y/2}.
$$

Both terms decrease for $y\ge y_0$; the endpoint upper is 0.180289.
Combining twice this value with the inherited tail amplitude is less
than 2605571. The exact stored threshold is slightly larger than the
printed lower one. All three relative upper bounds are below
$4.56\times10^{-10}$ at the exact threshold.

## 6. Derivatives and what this theorem does not need

[Recentered mixed C3](results/recentered_c3.json) controls radial
coefficients and finite two-leg times at the aligned model label.
[The inverse certificate](results/growing_inverse.json) supplies
absolute event-root C3 amplitudes with explicit polynomial growth
for every $R\ge64$. These are useful optional derivative results.
Relative C3 differences of the complete event-root map, and a
source-weighted leading coefficient, are not claimed. They are not
assumptions silently inserted into the geometric theorem: the proof
above uses only value comparison, a first clock slope and complete
near-root support. The finite-methods manuscript also does not require
global convexity or percent-level accuracy of every archived case.

The remaining external review obligations and evidence-based assessment
of research completion are listed in [the closure packet](closure_plan.md).
