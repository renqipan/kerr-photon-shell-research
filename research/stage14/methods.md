# Root contraction and the original midpoint-deviation functional

This stage keeps the exact critical benchmark, $\kappa=10^{-3}$, $n=20$,
$R_o=30$, $R_s=10$, $w\le0.01$, and $Z\in[0,24]$. It computes geometric
areas, with the event convention and canonical branch inherited from
stages 8–13. It is not a manuscript or a new full-shell asymptotic theorem.

## Adaptive contraction of the midpoint predictor

Stage 13 enclosed the exact predictor

$$
M_D=\int_0^{24}\sum_\sigma A_\sigma(Z,1/2)\,dZ,
\qquad A_\sigma=-\frac{G_\sigma w}{E_v},\quad v=\log w.
$$

Its six inconclusive leaves contributed only about 0.43% of the total
enclosure width. The work queue first resolves them, then splits the
largest remaining interval widths. Every child receives a **new** validated
event-root rectangle on its sublabel interval. The finite-time derivative
is integrated again on that contracted rectangle.

The enclosing parent's density interval is also valid on either half of
its label interval, so its integral bounds scale by one half. The
intersection with the new child interval is retained. A failed replacement
keeps the whole parent. Disjoint certificates stop the run. Every successful
intermediate child, its root proof, and its derivative ball are archived;
the final leaf list alone would not justify constraints inherited from
intermediate parents.

## Third-order time jets at fixed fold label

The new kernel follows the outer radial root and implicitly differentiates
$\Theta_o=\epsilon Z^2$ through order three. Its coefficients are ordinary
Taylor coefficients, so

$$
E_v=E_1,\qquad E_{vv}=2E_2,\qquad E_{vvv}=6E_3.
$$

The finite radial-time derivatives are computed by branch-checked complex
Arb quadrature of the regularized real integral. No source-phase pole
integral is differentiated. Angular jets are evaluated through the real
amplitude representation

$$
F(s\mid m)=\phi\int_0^1
\frac{dr}{\sqrt{1-m\sin^2(\phi r)}},\qquad \phi=\arcsin s.
$$

The complete amplitude uses the constant $\phi=\pi/2$, avoiding derivatives
of $\arcsin(1)$. Repeated Carlson duplication is retained as an auxiliary
diagnostic; its interval dependency became excessive on some broad boxes.
The physical cover uses the amplitude quadrature instead. The jet order is
set explicitly at kernel entry, since inherited modules use second-order
series with a different global truncation setting.

Let $P=G_\sigma w$. Then

$$
A=-\frac P{E_v},\qquad
A_{tt}=
-\frac{P_{vv}}{E_v^3}
+\frac{3P_vE_{vv}}{E_v^4}
+\frac{PE_{vvv}}{E_v^4}
-\frac{3PE_{vv}^2}{E_v^5}.
$$

The implementation intersects this expression with the equivalent
Taylor-quotient expression. Inverse powers of the negative first derivative
are bounded by monotone endpoint evaluation. Forming a wide interval power
first can unnecessarily include zero, even when the original derivative is
strictly negative. All interval operations still use outward rounding.

The first derivative is additionally restricted by a validated positive
reference-moment bound when available. Otherwise the canonical strip lower
bound is valid on the actual event layer. This restriction supplies no
unproved sign assertion outside that layer.

## A direct bound for the original absolute-deviation functional

Define

$$
A^e(Z,t)=\frac12\sum_\sigma[A_\sigma(Z,t)+A_\sigma(Z,1-t)],
$$

$$
E_{\mathrm{mid},D}
=\int_D\int_0^1
\left|A^e(Z,t)-A^e(Z,1/2)\right|\,dt\,dZ.
$$

For one sign, Taylor's integral remainder gives

$$
\left|\frac{A(t)+A(1-t)}2-A(1/2)\right|
\le \frac12 \sup_{0\le r\le1}|A_{tt}(r)|\,(t-1/2)^2.
$$

Since $\int_0^1(t-1/2)^2dt=1/12$, a uniform curvature bound $H_\sigma$
on a label interval $I$ yields

$$
E_{\mathrm{mid},I}\le \frac{|I|}{24}\sum_\sigma H_\sigma.
$$

This controls the original integral of absolute deviations, rather than
only the difference between two independently enclosed integrals.

The complete canonical event strip contains every $t\in[0,1]$. Each
label/sign group's full logarithmic-width interval is partitioned, and the
maximum curvature across **all** width boxes is used. The coefficient
$1/24$ is applied only when the entire group is covered successfully.

There is an independent fallback. If $0\le A_\sigma(Z,t)\le C_\sigma$
throughout a canonical label interval, its symmetric midpoint deviation is
at most $C_\sigma$. Thus $|I|C_\sigma$ bounds its whole contribution. The
fallback is summed separately on the original fine canonical strips.
Every inconclusive width box causes the entire corresponding group to
retain this fallback. The outer part $Z\ge12$ also uses it without declaring
its contribution zero. The smaller of the complete curvature bound and
the complete fallback is retained for each group.

The historical complete outside-strip proof has zero unresolved main-domain
charges for this benchmark. Hence

$$
|\Omega-M_D|\le E_{\mathrm{mid},D}+T_D,
$$

where $T_D$ is the certified entire complementary geometric budget. This
does not define or bound the original midpoint functional on that complement.

## A local relative order for midpoint approximation

Here the label window is fixed and compact, the scaled order
$s=bn$ stays in a positive compact interval, $b=\kappa^{1/3}$, and the
observer parameters stay in the domains of the preceding compact Kerr
analysis. Assume the canonical limiting root is simple, its width remains
in a positive compact interval, and the limiting event slope is separated
from zero. These are the compact-window hypotheses used in stage 12.

For pointwise bounds $-E_v\ge m>0$, $|P_{v^j}|\le L_j$ for $j=0,1,2$,
$|E_{vv}|\le J_2$, and $|E_{vvv}|\le J_3$, the exact identity implies

$$
|A_{tt}|\le
\frac{L_2}{m^3}
+\frac{3L_1J_2+L_0J_3}{m^4}
+\frac{3L_0J_2^2}{m^5}.
$$

These quantities can be enclosed at finite parameters without fitting any
asymptotic coefficient.

For the asymptotic order, set $x=b^2X$, $w=b^4\delta$, and $\rho=b^2p$.
The regularized time integral has the form

$$
b\Lambda_j
=2\int_0^{V_j/b}
\frac{du}{\sqrt{\bar A+\bar B u^2+C u^4+b^2u^6}}.
$$

On the stated fixed compact sets its normalized coefficients and their first
three log-width derivatives are bounded, while the positive denominator
coefficients have common positive lower bounds. Each of the first three
derivative integrands has a common $C/(1+u^2)$ majorant: its numerator has
degree at most $4j$ and the denominator grows at least as
$(1+u^4)^{j+1/2}$. Moving-endpoint terms stay bounded and vanish in the
normalized limit. The fold constraint and angular period are smooth on the
same compact sets, including the one-sided visible-edge limit. Consequently
$E_{v^j}=O(b^{-1})$ for $j=1,2,3$ and $-E_v\ge c/b$ for small $b$.

The exact screen kernel gives $P_{v^j}=O(b^{\alpha-1})$ for $j=0,1,2$,
where $\alpha=6$ in the critical fold chart and $\alpha=7$ in the ordinary
visible chart. The displayed finite-parameter inequality therefore gives
$A_{tt}=O(b^{\alpha+2})$. On a nonempty positive compact window with
area bounded below by $c_*b^\alpha$,

$$
\frac{E_{\mathrm{mid},I}}{\Omega_I}
=O(b^2)=O(\kappa^{2/3}).
$$

This is a **local midpoint-approximation rate** under the stated prior
compact-window inputs. It is not the relative remainder of the leading
single-order area coefficient, and it is not a uniform full-shell power
law. Neither growth of its constants on expanding windows nor complementary
curvature control has been established here.

## A sufficient convexity criterion for subsequent work

With $m=-E_v>0$, $a=P_v/P$, $q=P_{vv}/P$, $y=E_{vv}/m$, and
$r=E_{vvv}/m$, the curvature can be written as

$$
A_{tt}=\frac P{m^3}[q+3ay+3y^2+r]
\ge\frac P{m^3}[q-\tfrac34a^2+r].
$$

Thus a validated nonnegative lower bound for the final bracket proves
convexity independently of the second-event-derivative value. If convexity
were proved for both signs throughout a complete domain, then
$E_{\mathrm{mid},D}=\Omega_D-M_D$ there. The current archive does **not**
assert that global sign certificate; the criterion is a rigorous analytic
tool for a future refinement.

## Validation and limitations

Independent MP80 scalar derivatives use isolated quartic roots and real
Legendre elliptic integrals. They test the first three event derivatives and
the density curvature at sixteen finite rays; these diagnostics do not
supply the interval bounds. Full partitions, exact binary balls, root
inequalities, positive sums, selected expensive-kernel replays, and immutable
input hashes are audited separately. The original full-shell BV functional,
the complementary midpoint functional, and an explicit uniform full-shell
single-order asymptotic relative remainder remain open.
