# Quantitative single-order area limits near the critical Kerr inclination

Internal manuscript revision, stage 26, 2026-11-27. The finite methods companion
reports physical estimates at finite spin. This manuscript concerns
the joint near-extremal, high-order limit.

Fix source radius 10, observer radius 30, the physical shell
$\eta_c\ge0$ and $0<w\le0.01$. Set $b=\kappa^{1/3}$,
$s=nb\in[1,6]$ and $i=i_*+b^2\nu$ with $|\nu|\le1$.
Define the common physical reference label $Z=\sqrt{\Theta_o}/b$.
The geometric density sums positive physical branches and both signs,
with zero extension off their phase support. The geometric observables
are the complete area $G$, the mass $M$ of its isolated midpoint
trace, and the original symmetrized absolute midpoint functional
$\mathcal E$, defined in the [support proof](../stage23/closure_proof.md).

The leading model label solves $8X_0-4/X_0^2+C_i\nu=Z^2$.
Its width $\delta_s$ solves $J_0(X_0,\delta_s)=s$. Put
$a_0=P_*\delta_s/(-J_{0,v})$ and $C(s,\nu)=2\int_0^\infty a_0\,dZ$.
The geometric coefficient exceeds $2.407306654231\times10^{-11}$.
For the static equatorial cap of radius $0.4$ at fixed azimuth, its
leading coefficient is $p_{0.4}C$, where the polar occupation
$p_{0.4}\simeq0.03919701704723$ has a continuous quadrature
certificate and an independent MP80 check. See the
[coefficient calculation](../stage24/source_limit.md).

The internal geometric theorem bounds all three quantities

$$
\left|G/(\kappa^2 C)-1\right|,\qquad
\left|M/(\kappa^2 C)-1\right|,\qquad
\mathcal E/(\kappa^2 C)
$$

by $91\kappa^{1/6}$ for $\kappa\le1.0476312611\times10^{-18}$.
For $G$ and $M$ alone, positivity permits a bound of
$78\kappa^{1/6}$ for $\kappa\le3.4782582787\times10^{-18}$.
Separate 1% rows and domains appear in the
[results table](results_summary.md). The complete near-root support
follows from the transverse clock estimates and bracketing levels.
The comparison uses the relative change of the positive model clock,
then integrates over a fixed phase-independent fold core. Far branches,
turning labels and moving support boundaries carry area and midpoint
mass charges in the common reference convention. See the
[improved clock estimate](phase_and_clock.md), the
[inherited geometric proof](../stage25/geometric_proof.md) and the
[inherited tail proof](../stage24/threshold_proof.md).

The actual cap-area theorem bounds

$$
\left|A_{\rm cap}/(\kappa^2p_{0.4} C)-1\right|
\le 169\kappa^{1/6},
\qquad 0<\kappa\le3.8639959178\times10^{-20}.
$$

The reference clock and azimuth slopes are composed at the
same recentered model event. A weighted positive radial moment
controls the first derivative of the complete radial azimuth.
The proof includes the observer and repeated polar cycles in the
angular derivative, integrates the polar edge in phase, and
uses a positive occupation comparison with a frozen-speed
periodic primitive. The first clock derivative compares the
physical and limiting quartics with their common sextic before
bounding the remaining model difference. The fold derivative
improves the window dependence of label and width recentring.
The omitted mass is
controlled by the existing geometric tail. See the
[phase and clock proof](phase_and_clock.md) and the
[inherited source setup](../stage25/source_proof.md).
A source-weighted isolated midpoint expansion remains open.

The completion criterion for the quantitative manuscript is a coherent
and reproducible proof chain with explicit constants and quantifiers.
The internal geometric and fixed-cap statements now have such estimates
in their stated domains. Before an external claim, the sign and
coordinate conventions, quantitative radial and angular comparisons,
and completeness/tail dependencies need independent review. This
review is deferred. For a useful finite-spin asymptotic approximation,
both threshold tables need further improvement. Practical estimates
at the benchmark spin use the separate [finite-methods draft](finite_methods_draft.md).
