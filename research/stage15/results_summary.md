# Stage 15 results: tighter midpoint control and a full-shell BV obstruction

The main functional benchmark is $\kappa=10^{-3}$, $n=20$, the exact
critical inclination, $R_o=30$, $R_s=10$, $w\le0.01$, $Z\in[0,24]$.
The geometric grid results below have a separate 103-case scope.

| Certified quantity | Result |
|---|---|
| Exact midpoint predictor $M_D$ | [1.5811950240E-8, 1.6057485171E-8] sr |
| Error of the exact predictor for the complete geometric area | at most 1.77886% of its positive lower bound |
| Original main absolute-deviation functional $E_{\rm mid,D}$ | at most 6.8383326386E-10 sr |
| That deviation upper bound / full geometric lower bound | at most 4.28778% |
| Reduction of the original deviation upper endpoint from stage14 | at least 25.1808% |
| Whole-phase convexity for both sign densities | certified on $0\le Z\le3/8$ |
| Original midpoint deviation on $1.9\le x\le2.1$, both signs, all phases | at most 1.5285099819E-23 sr |

1024 new midpoint splits produce 6144 complete leaves. The midpoint
enclosure width decreases by 17.0656% from stage14. The scalar midpoint of
this new interval is 1.5934717706E-8 sr, with an error bound of 1.00908%; its scalar
error need not improve when the functional enclosure contracts. The exact
functional error, the chosen scalar error, and the original integral of
absolute deviations are different quantities.

The normal form reuses 16,384 certified third-derivative boxes. Fresh
quadrature on 8,192 narrower boxes establishes 2048 local convex boxes;
96 also pass the weaker criterion independent of the available $y$ range.
The complete convex region uses 16 adjacent label intervals per sign.
There are 32 sign intervals where the independent area-minus-midpoint
bound improves the curvature upper bound. No complete-main convexity is
claimed. Outside the refined regions, all earlier curvature or positive
density bounds remain charged.

## All 103 geometric budgets

Relative to the strongest stage12 envelopes, 90 main upper bounds and
66 complementary upper bounds improve. The largest main improvement
factor is about 6.7576. The largest complementary factor is about 1.3080.
The three low-order complement covers each contain 96,000 complete leaves.
The tube audit replays 104,766 exclusions and 53,769 binary splits.

The enclosure radius divided by its center ranges from about 0.45935%
to 99.35466%. Only one case is below 1%; 53 cases remain above 50%.
These are geometric interval diagnostics, not errors of the critical
midpoint predictor. Its 1.78% posterior bound cannot be extrapolated to
the parameter grid. The new curvature and original midpoint-functional
covers have not been carried out for all 103 cases.

![Independent geometric envelope radii](results/grid_enclosures.svg)

## A certified complementary stationary point changes the BV strategy

On the actual sign-minus midpoint event branch, interval phase speeds
have opposite signs at $x=1.9$ and $x=2.1$. Independent MP80 values are
approximately $0.254778721296945$ and $-0.250805170508270$.
64 complete root charts, with 63 certified overlap junctions, join these
events analytically. All observer densities are positive, angular
singularities are avoided, and the event slope stays negative.
Hence at least one $x_*\in(1.9,2.1)$ satisfies $\Phi_t(x_*,1/2)=0$.
The whole interval lies outside the declared main domain.

The old $B=A/\Phi_t$ formula presupposes positive phase speed. It cannot
be extended across this point as a positive finite full-shell BV budget.
The natural orientation-independent density $A/|\Phi_t|$ has a divergent
midpoint integral, because $A>0$ and the analytic speed has a finite-order
zero. A signed principal value would not supply the required positive
error bound. This is a concrete Kerr obstruction, replacing the merely
hypothetical stationary-point warning in the earlier records. It does not
imply divergence of physical geometric or cap areas.

The exact density $A=-Gw/E_v$ remains regular. A new ordinary-label kernel
and a scaled hyperbolic quadrature map certify 512 C3 boxes covering both
signs and all phases on the stationary annulus. The tangent pilot had
428 nonfinite boxes, all retained through a complete fallback; none remain
nonfinite with the hyperbolic map. The conservative density fallback still
gives the smaller annulus integral bound. This is a new complementary
midpoint-functional bound, not a complete complementary cover.

## Computable constants, with their finite-parameter scope

The following upper bounds use
$C_{\rm mid}(L)=E_{\rm mid,[0,L],U}/(\kappa^{2/3}\Omega_{[0,L],L})$
at this finite benchmark.

| Window endpoint $L$ | $C_{\rm mid}(L)$ upper bound |
|---|---|
| 0.375 | 0.8529558 |
| 1.5 | 2.517922 |
| 3.0 | 3.443073 |
| 6.0 | 4.117343 |
| 12.0 | 4.261372 |
| 24.0 | 4.287771 |

These complete finite-window constants do not bound their growth as
$\kappa\to0$ and $L\to\infty$. [The methods](methods.md) give an explicit
conditional balancing lemma, including its constant and exponent. Its
Kerr uniform-growth and complementary hypotheses remain open. A uniform
full-shell leading single-order relative power remainder is not proved.

## Validation and immutable inputs

All 103 necessary-width budgets, the complete low-order trees, every new
midpoint split, reused curvature algebra and complementary root charts
pass their audits. Selected costly derivatives are replayed. Independent
MP80 diagnostics cover 16 main kernel points and both complementary
endpoint phase/curvature points. All 1217 stage12–14 manifest entries remain
unchanged. The earlier independent ODE/Hamilton checks are inherited;
there is no claim of a new whole-shell trajectory validation.

See [machine-readable validation](results/validation.json),
[audit](results/audit.json), and [proof scope](methods.md).
