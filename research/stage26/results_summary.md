# Stage 26 results

26–27 November 2026

## Uniform critical-family bounds

Fix source and observer radii 10 and 30, respectively, and the physical
width band $0<w\le0.01$. The statements below are uniform for
$|\nu|\le1$ and $s=n\kappa^{1/3}\in[1,6]$. For the same leading
coefficient $C(s,\nu)$ as in stage 25, the quantities bounded are
$|G/(\kappa^2C)-1|$, $|M/(\kappa^2C)-1|$, and
$\mathcal E/(\kappa^2C)$, where $M$ is the isolated midpoint mass and
$\mathcal E$ is the original symmetric absolute midpoint functional.
The actual cap area error is $|A_{\rm cap}/(p_{0.4}\kappa^2C)-1|$
with $p_{0.4}\simeq0.03919701704723$ for a static equatorial cap
of angular radius $0.4$ at fixed azimuth.

Each row bounds the stated error by $A\kappa^{1/6}$ from zero up to the
displayed cutoff. Cutoffs are rounded down.

| Quantities | Error target | $A$ | Upper limit on $\kappa$ |
|---|---:|---:|---:|
| $G,M,\mathcal E$ | 25% | 178 | $4.6951575726\times10^{-18}$ |
| $G,M,\mathcal E$ | 10% | 91 | $1.0476312611\times10^{-18}$ |
| $G,M,\mathcal E$ | 1% | 19 | $1.8252224314\times10^{-20}$ |
| $G,M$ | 25% | 178 | $7.3634728339\times10^{-18}$ |
| $G,M$ | 10% | 78 | $3.4782582787\times10^{-18}$ |
| $G,M$ | 1% | 15 | $6.0599518825\times10^{-20}$ |
| Actual cap area | 25% | 319 | $1.7317228272\times10^{-19}$ |
| Actual cap area | 10% | 169 | $3.8639959178\times10^{-20}$ |
| Actual cap area | 1% | 34 | $4.9871871122\times10^{-22}$ |

For the cap, the 10% row gives an error upper of 9.827% and improves
the previous threshold by more than $6.21\times10^{28}$. The selected
core and tail radii are $R=37.44$ and $r=23.4$ at the cutoff. The
weighted phase moment ties the first radial derivative to the same
positive radial kernel that controls the unperturbed azimuth. The
clock comparison retains the common sextic before taking the scaled
width derivative. Local fold slopes reduce the quadratic width
recentring error from $R^5b^2$ to $R^3b^2$. Integrating the latitude
edge in phase uses the semicircle identity and makes its error
quadratic in $b=\kappa^{1/3}$
up to window factors. In the cap budget before integer rounding of
the overall coefficient, speed accounts for about 75.2%,
density for 16.8% and tail for 7.4%. The latitude and periodic
primitive terms together are below 0.7%. Within the speed estimate,
the same-point phase comparison accounts for about 50.6% of the
numerator, clock comparison for 29.9%, and azimuth recentering for
19.5%. The radius-10 tail certificate and its improved rate are
inherited. The window search
covers the grids recorded by the certificates.

At the geometric 10% cutoffs, the rounded error uppers are 9.171%
for all three quantities and 9.602% for the area and positive midpoint
mass alone. The latter bounds use a one-sided positive tail charge
and one core density error. These thresholds are still far below
$\kappa=10^{-3}$, where errors must be assessed using finite-spin
certificates. [Derivations](phase_and_clock.md) ·
[Cap certificate](results/weighted_phase.json) ·
[Common geometry](results/clock.json) ·
[Area and midpoint](results/area_clock.json)

## Two finite low-order shells

For reference cases 0 and 1, take $\kappa=10^{-3}$ and $n=7$.
The original ordinary label is $\log(x/\epsilon)$. An interval
sieve keyed to $t=1/2$ completes the inner fold in both cases and the
outer fold at $85^\circ$. A wider all-phase sieve completes both
ordinary segments and the $75^\circ$ outer fold. Positive midpoint
masses are added to independent complement area bounds.

| Case | Complement midpoint upper (sr) | Whole-shell original functional upper (sr) | Upper divided by positive geometric lower |
|---|---:|---:|---:|
| 0, $75^\circ$ | $1.9922291298\times10^{-5}$ | $4.9494942315\times10^{-5}$ | 17.598 |
| 1, $85^\circ$ | $8.8610062022\times10^{-6}$ | $3.6421552309\times10^{-5}$ | 13.802 |

These are complete bounds on the two original functionals. Their
size limits their quantitative use. In the 103-case archive, cases
0, 1, 3, 5, 6, 10, 12, 17 and 24 now have complete original
functional bounds. The 94 remaining cases retain their declared
physical main coverage. [Proof](low_order.md) ·
[Budget and trace provenance](results/complement_budget.json)

## Critical finite benchmark and direct phase quadrature

| Budget | Certified enclosure or upper |
|---|---|
| Main-domain original BV upper | $9.9410097743\times10^{-11}$ sr |
| Main-domain azimuthal average | $[5.4539858115,7.0120348053]\times10^{-10}$ sr |
| Whole complement cap discrepancy upper | $2.2659540016\times10^{-17}$ sr |
| Residual geometric charge included in the complement | $8.3750972744\times10^{-25}$ sr |
| Whole-shell original geometric midpoint functional upper | $2.474164105459\times10^{-10}$ sr |
| Whole-shell true source fraction | $[2.771222\%,5.019672\%]$ |

The direct quadrature pilot covers both signs and complete phases on
$Z\in[0.125,0.12890625]$, a strip 256 times as wide as the stage 25
pilot. Its 900 leaves yield a direct interval of about
$[2.0874\times10^{-13},1.0269\times10^{-12}]$ sr. The restricted BV
interval is about $[5.2439,6.8937]\times10^{-13}$ sr. With a
transverse derivative along the same event root, the phase interval
on six test cells is 37.4–44.2% as wide as its independent value
enclosure. Replaying the complete phase partition with this
derivative brings the number of unresolved boundary cells from
432 to 192.

On these 192 cells, use an additional phase derivative and one
central point enclosure per cell. Bound the phase on each equal-area
subrectangle by the two directional derivatives. The resulting
direct interval is $[5.8211414388,6.3593542187]\times10^{-13}$ sr,
of width below $5.383\times10^{-14}$ sr. The lower bound on the
symmetric BV width is $1.0246\times10^{-13}$ sr. Replacing this
strip in the positive shell integral improves the lower and upper
area bounds by about $5.77\times10^{-14}$ sr and
$5.34\times10^{-14}$ sr, respectively. The whole-shell source
fraction remains widely bounded. [Continuation proof](transverse_phase.md) ·
[Independent value quadrature](results/wider_direct.json) ·
[Direct strip](results/transverse_tiles.json) ·
[Full source budget](results/source_budget.json)

## Verification and manuscript status

Six independent evaluations check the weighted phase inequality,
the sextic derivative comparison and the fold alignment. The outward interval estimates,
trace partitions and their recombination provide the certificates.
Both working manuscripts include the updated statements and
the remaining checks. See the [finite methods draft](finite_methods_draft.md)
and the [quantitative theory draft](theory_draft.md). Independent external
review remains deferred.
