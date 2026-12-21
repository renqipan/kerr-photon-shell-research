# Stage 21: mixed derivatives, inverse amplitudes and radial growing tails

The results below are quantitative ingredients of a uniform theorem.
Their domains and unresolved assumptions remain part of each statement.
The critical leading **model** coefficient lower bound from stage 20 is
$C(s,\nu)\ge2.407306654231\times10^{-11}$ for $1\le s\le6$, $|\nu|\le1$.
It is not yet a finite-spin coefficient expansion estimate.

## Mixed radial coefficient jets

Use $u=\log x$, $v=\log w$ and the regular root state

$$
S=\rho+x+z,\quad z=\kappa^2/x^2,\quad
q=\rho/S,\quad t=\rho/(\rho+x),\quad q_h=x/(x+z),\quad
e=\frac{w(\rho+x)}{\rho^2S}.
$$

The regular functions $R=\partial_v\log\rho$ and
$D=\partial_u\log\rho$ are the exact
[stage-18](../stage18/normalized_jets.py) and
[stage-20](../stage20/critical_radial.py) functions. At fixed
$w$, the ordinary label vector field is

$$
(x_u,z_u,\rho_u)=(x,-2z,\rho D),
$$

$$
q_u=q(1-q)[D-(3q_h-2)],\quad
t_u=t(1-t)(D-1),\quad(q_h)_u=3q_h(1-q_h),
$$

$$
e_u/e=-(2+q-t)D+(1-t)-(1-q)(3q_h-2).
$$

At fixed $u$, the $v$ vector field is the inherited root ODE. A bivariate
interval Taylor algebra solves first the label jet and then the width
jet, retaining every monomial of total degree at most three. The exact
positive coefficients $A,B,C$ are normalized by their own base values;
no division by a vanishing base root or scale is introduced.

For critical labels use $Y=\Theta/b^2$, $b=\kappa^{1/3}$. Implicit
reversion of the exact potential jet uses
$\Theta_u/h\ge8$ and $\mu=b^2/h\le1$. It composes the ordinary jets into
all $\partial_Y^p\partial_v^q$ derivatives, $p+q\le3$. The 144 closed
parameter cubes in [the mixed certificate](results/mixed_C3.json) cover
$S\le2^{-20}$, $\eta=w/h\le2^{-10}$, $|e-1|\le16S$, with the inherited
critical near-branch conditions. These are uniform bounds, not sampled
mixed derivatives.

The conversion to $Z=\sqrt Y$ is regular:

$$
\partial_Z=2Z\partial_Y,\quad
\partial_Z^2=2\partial_Y+4Z^2\partial_Y^2,\quad
\partial_Z^3=12Z\partial_Y^2+8Z^3\partial_Y^3.
$$

The same identities apply after width differentiation. Six independent
MP80 implicit-root checks test the mixed orders $(1,1)$, $(2,1)$ and
$(1,2)$ as well as the first label derivative.

## Finite two-leg time comparison

Write $Q=A+B y^2+C y^4+y^6$. Positive coefficient weights transfer the
normalized coefficient bounds to $Q/Q(0)$. Applying the exact Taylor
polynomial of $(1+\delta)^{-1/2}$ and integrating against the positive
base kernel bounds the infinite time and all its mixed derivatives.

The finite source/observer endpoints are included, not frozen. For
$V^2=R-1-x-\rho$, substitution $y=V/z$ gives the endpoint tail

$$
2\int_V^\infty\frac{dy}{\sqrt Q}
=2\int_0^1\frac{z\,dz}{V^2
\sqrt{1+Cz^2/V^2+Bz^4/V^4+Az^6/V^6}}.
$$

Its mixed jets are regular on $0\le z\le1$, $V^2\ge4$. The certificate
encloses this positive integral and each differentiated coefficient.
It therefore supplies absolute mixed bounds for the finite time in
both ordinary and critical coordinates.

For pure width derivatives, the difference from the frozen-$x$ exact
time has the stronger estimate

$$
|\Lambda_{\rm crit}^{(j)}-\Lambda_{\rm frozen}^{(j)}|
\le\eta(T_j\Lambda_\infty+F_j),\qquad j=1,2,3.
$$

The outward multipliers are $T_j\le(2.192774,23.720642,275.633667)$;
the small finite-endpoint constants $F_j$ are recorded in
[time_comparison.json](results/time_comparison.json). The endpoint
difference uses the full third-order chain rule and the stage-19 drift
constants. This closes an integrated **critical-versus-frozen** comparison.
It does not turn the absolute mixed bounds into small mixed model
differences, or remove the finite-spin recentering error.

## Event inverse amplitudes on a common window

Fix $R=64$, $D=989157765$, $1/R\le X\le R^2$, $w\le Db^4$,
$0\le Z\le4R$, $|\nu|\le1$ and $1\le nb\le6$. The sufficient
common window condition from stage 20 ensures the coefficient cubes,
period bounds, positive denominators and $\Theta\le0.1$.

The fixed-$x$ positive quadratic moment gives
$-\Lambda_v\ge c_r/\sqrt S$. Critical label motion costs at most
$\eta[U_1(M_u\Lambda_\infty+F_u)]$. At any physical event,
$\Lambda\le(n+1)T_{\max}$ and the finite endpoint tail bounds
$\Lambda_\infty$. This event-value inequality is used after
differentiation, not differentiated as if it were an identity.
Period drift and the complementary initial polar-phase representation
give the remaining $C_E Db$ error. Thus

$$
-E_v\ge\frac1b\left[
\frac{c_r}{T_{\max}\sqrt{2R^2+4\sqrt D}}-D b^2C_E\right].
$$

Enforcing the explicit threshold makes the bracket at least half its
first term. The [inverse certificate](results/event_inverse.json) gives

$$
-E_v\ge\frac{0.0002065935121}{b},\qquad
0<\kappa\le7.1326678979\times10^{-21}
$$

on this window. The period and initial-phase mixed jets are integrated
directly. The complementary initial sine is $bZ H$; keeping this factor
avoids a spurious singularity at $Z=0$.

Implicit Taylor reversion of $bE$ in label and $\tau=b(t-t_0)$ gives all
mixed inverse derivatives through total order three:

$$
|\partial_Z^p\partial_t^q\log w|\le I_{pq}b^q,
\qquad p+q\le3.
$$

The corresponding bounds for width derivatives divided by $w$ are also
recorded. For example, $I_{01}\le4840.598691$,
$I_{11}\le3.710185713435\times10^{15}$ and
$I_{03}\le8.349463711221\times10^{21}$. These constants are deliberately
conservative. The construction contains only finite Taylor operations,
integrals with uniformly positive base denominators, polynomial label
factors, and the explicit slope inverse. It gives a computable growth
recipe; the numerical table here is for the specified window.

Four independent MP80 radial quadratures and analytic differentiated
integrands check the first inverse slopes and finite-time drift. The
higher inverse orders use the exact implicit Taylor argument. These are
bounds at physical event roots in the window. Necessary width membership
and inclusion of all uncharged events in a common growing window are
proved below. A small finite-parameter difference of these inverse jets
from the aligned leading inverse is still a separate obligation.

## A global necessary physical width

The stage-6 analytic global comparison gives $A/A_0\ge1/1536$ and
$A_0\ge4p(p+h)\ge4w$. Therefore $A\ge w/384$, $B>0$, $C\ge4$.
Dropping positive terms and extending both finite radial legs gives

$$
\Lambda\le C_\Lambda w^{-1/4},\qquad
C_\Lambda=2\sqrt2\,384^{1/4}
\frac{\Gamma(1/4)^2}{4\sqrt\pi}.
$$

A fresh elementary polar bound uses $q<28$, $|\ell|<9$ throughout
$0<\kappa\le0.01$, $0<w\le0.01$ on the physical shell. The polar
integrand denominator squared is at most its discriminant, which is
less than 144. Thus $T\ge\pi/12$. At every physical integer event,
$N\ge n-1\ge1/(2b)$ for $nb\ge1$, $b\le1/2$, and hence

$$
w\le\left(\frac{2C_\Lambda}{T_{\min}}\right)^4b^4
\le989157765\,b^4.
$$

[global_width.json](results/global_width.json) stores all directed
comparisons and identifies the inherited analytic coefficient lemma.
This is a necessary tube for actual events, not a width chosen from a
leading-model root bound. The high-width complement above it is empty.
The bounds follow from $\max_{0<x<3}(1+x)^3(3-x)=27$,
$2zx\le x(3-x)/2\le9/8$ and the width band. In particular,
$q\le27(1+0.015)^2/0.9999<28$ and
$|\ell|\le(7+0.0001+9/8+0.02)/\sqrt{0.9999}<9$.
The polar discriminant is at most
$\sqrt{110^2+112}<144$, which supplies the displayed period bound.

## Uniform radial growing-window complement

The new argument treats the actual original functional, including its
isolated midpoint trace. It does not use $1/|\Phi_t|$.

For $R\ge64$, consider the intermediate region
$b^2R^2\le x\le0.1$, $|\nu|\le1$, $1\le nb\le6$. There
$\zeta=\kappa^2/x^3\le R^{-6}$ and
$|(i-i_*)/x|\le R^{-2}$. A normalized inverse-root graph covers the
complete width band $0\le w\le0.01$ with 293 adaptive boxes. Its
positive derivative and endpoint width prove complete graph coverage.
The certified $w/\rho^2$ lower bound exceeds $1/16$; the endpoint
$\rho=0.4$ already reaches widths greater than $0.01$.
The radial polynomial has at most two positive roots; its positive
derivative at this branch selects the outer crossing. Thus the graph
covers the required physical outer root, not a disconnected root branch.

Put $d=w/h^2$. With positive $A\ge a h\sqrt w$, $B\ge c h$, split the
two-leg integral at $y=\sqrt h$. Its upper obeys

$$
\sqrt h\,\Lambda\le L\log(1/d)+C_0
$$

when $d\le1$; for $d\ge1$ it is at most $C_0$. The event lower bound
forces $d<1$ and then

$$
w\le h^2 A_0 e^{-c n\sqrt h},\qquad
c\ge1.1338110441053.
$$

This relative-width estimate retains the factor $h^2$. A bound only in
absolute width would lose the powers needed for a single-order tail.
The necessary tube has $\rho/h\le4\sqrt d$. Positive quadratic moments,
period drift and an initial-phase bound with its observer square root
cancelled give $-E_v\ge m/\sqrt x$ at every event. The screen satisfies
$G\le C_G/\sqrt x$. Consequently both the single-order geometric mass
and the isolated midpoint trace are bounded by a constant times
$\int x^2 e^{-cn\sqrt x}\,dx$.

The common-fold sheet restriction may have a moving support boundary.
Coarea preserves its total positive mass and its fixed-phase trace.
Thus the original restricted functional is at most their sum. Extending
the remaining positive integral yields

$$
\mathcal E_{\rm intermediate}\le K b^6 e^{-cR}P_5(cR),\qquad
P_5(y)=120+120y+60y^2+20y^3+5y^4+y^5.
$$

All constants are in [the growing-tail certificate](results/growing_tail.json).
The independent audit checks every adaptive root-graph partition as
well as replaying the interval inequalities. Four MP80 events check the
new intermediate region and raw invisible inner potential.

For the inner radial tail, collected physical inequalities give

$$
\Theta(x,w)\le\Theta(x,0)\le14b^2+10x-3\kappa^2/x^2.
$$

The width derivative is negative throughout the required small-radius
band. For $x\le b^2/R$, $R\ge3$, the upper is
$b^2(14+10/R-3R^2)<0$. This tail is invisible: its area, isolated
midpoint trace and original functional are all zero.

Choose $R(b)=\log(1/b)/c$. On the explicit threshold,
$R(b)\ge64$ and $b^2R(b)^2\le0.1$. Combining the intermediate result
with the retained fixed-far certificate gives the conservative bound

$$
\frac{\mathcal E_{\rm radial\ complement}}{\kappa^2 C(s,\nu)}
\le2.605569\times10^6\kappa^{1/6},\qquad
0<\kappa\le2.8687126243\times10^{-95}.
$$

For $y\ge c\,64>12$, $e^{-y/2}P_5(y)$ decreases, since
$P_5'(y)/P_5(y)\le5/y<1/2$. Using the left endpoint improves the
power amplitude by more than eleven orders over a global polynomial
majorant. The threshold remains exceptionally small. This is an explicit
radial-complement component, not a practical-spin accuracy theorem.

For the growing choice, put $y=\log(1/b)$ and
$Q(y)=2(y/c)^2+4\sqrt D$. The global width tube gives
$S\le b^2Q(y)$ and $\eta\le Db^2$. The collected potential upper bound
also gives $Z^2\le14+10R^2\le16R^2$ on the remaining radial window.
The common-cube and slope guards reduce to endpoint checks because
$e^{-2y}Q(y)$ and $e^{-2y}\sqrt{Q(y)}$ decrease for $y\ge12$.
All checks pass at the stored threshold in
[window_membership.json](results/window_membership.json). Thus every
uncharged event lies in the complete analytic window, with no missing
high-width part. The same geometric tail bounds actual cap area,
azimuth-average area and their discrepancy, since their weights are
bounded by one. Their normalization here remains the geometric model
coefficient, not an asserted finite-source leading coefficient.

The aligned mixed finite-parameter model differences and the finite-spin
leading-coefficient expansion remain open. The complete full-shell
relative $\kappa^{1/6}$ remainder therefore stays conditional.
