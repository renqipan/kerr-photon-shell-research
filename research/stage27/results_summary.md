# Stage 27 results and manuscript checks

27 November 2026

## Shared radial differences and source speed

The clock and azimuth comparisons use the same resolved turning root
and positive quartic moments. Integration by parts transfers the
$u^4$ error term to the constant slope moment. The relative quartic
derivative errors are bounded by $8100b^2R^2$ for the radial clock and
$8500b^2R^2$ for the radial azimuth, with $b=\kappa^{1/3}$.
The full speed budget also includes endpoint, sextic, angular,
recentring and clock-conversion errors. The explicit polar derivative
is charged after converting to speed, where it has unit event
derivative. At the selected cap 10% cutoff the same-point radial
and angular costs together account for below 0.15% of the speed
budget numerator. The recentering and clock conversion account for
about 52.9% and 47.0%, respectively.

The fixed-radius observations are uniform over
$|\nu|\le1$, $1\le n\kappa^{1/3}\le6$ and $0<w\le0.01$.
Each row bounds the stated relative error, or the geometric functional
divided by $\kappa^2 C$, by $A\kappa^{1/6}$ below the
displayed cutoff. The complete cap is normalized by
$\kappa^2p_{0.4}C$ with $p_{0.4}\simeq0.03919701704723$.

| Quantity | Target | $A$ | Conservative cutoff on $\kappa$ |
|---|---:|---:|---:|
| Actual cap | 25% | 252 | $9.0170458278\times10^{-19}$ |
| Actual cap | 10% | 130 | $1.7317228272\times10^{-19}$ |
| Actual cap | 1% | 28 | $1.6558044328\times10^{-21}$ |
| Geometry, midpoint and original functional | 25% | 158 | $6.3377998023\times10^{-18}$ |
| Geometry, midpoint and original functional | 10% | 84 | $2.5767571091\times10^{-18}$ |
| Geometry, midpoint and original functional | 1% | 17 | $3.5847970439\times10^{-20}$ |
| Geometry and midpoint | 25% | 144 | $7.3634728339\times10^{-18}$ |
| Geometry and midpoint | 10% | 70 | $5.8798524843\times10^{-18}$ |
| Geometry and midpoint | 1% | 14 | $1.2828918236\times10^{-19}$ |

The cap 10% row certifies an upper below 9.706% at the cutoff,
about a 4.48-fold threshold improvement over stage 26. It uses
$R=37.524$, tail radius $r=23.6$ and the inherited tail exponent.
The larger thresholds are still far below the finite benchmark
$\kappa=10^{-3}$. The finite search tests its stated grid.
[Proof](shared_radial_slopes.md) · [Window certificate](results/relative_speed.json)

## High-weight strips and the finite whole-shell cap

The four trials of width $1/16$ have direct intervals wider than
their restricted BV envelopes. On four subdomains of width $1/64$,
partition the label into four slices, and re-anchor the uncertain
phase boxes using certified point phases and both event derivatives.
The table reports the approximate width in steradians on each
complete smaller subdomain.

| $Z$ interval | BV plus average width | Direct width after re-anchoring |
|---|---:|---:|
| $[2,2.015625]$ | $1.057\times10^{-12}$ | $5.656\times10^{-13}$ |
| $[2.25,2.265625]$ | $1.043\times10^{-12}$ | $5.557\times10^{-13}$ |
| $[2.5,2.515625]$ | $1.056\times10^{-12}$ | $5.395\times10^{-13}$ |
| $[2.75,2.765625]$ | $1.051\times10^{-12}$ | $5.030\times10^{-13}$ |

These sixteen direct slices improve the archived BV interval
endpoints after local intersection. Their qualifying comparison
is against the evaluated BV-plus-average enclosure. The direct
widths remain above the proven lower bound on the symmetric BV
width for these higher-label slices. The stage 26 low-label strip
supplies the earlier strict comparison to a width floor.

The new subdomains account for about 1.19% of the previous full-shell
cap area interval width as measured by their old BV-plus-average
budgets. Recombination improves the full-shell lower and upper
area bounds by $1.0172\times10^{-12}$ sr and $1.0253\times10^{-12}$ sr,
respectively. The full-shell interval width decreases by about
0.576%. The actual source fraction is now bounded by
$[2.777541\%,5.013243\%]$ and remains wide.

| Independent finite benchmark budget | Value |
|---|---|
| Original main BV upper | $9.9410097743\times10^{-11}$ sr |
| Main azimuth-average interval | $[5.4539858115,7.0120348053]\times10^{-10}$ sr |
| Complete complement cap discrepancy upper | $2.2659540016\times10^{-17}$ sr |
| Included residual geometric charge | $8.3750972744\times10^{-25}$ sr |

[Direct method](weighted_strips.md) · [Per-strip results and shell recombination](results/source_comparison.json)

## Finite case comparison

At $n=7$, the certified upper for the inner midpoint mass decreases
by 38.35% at $75^\circ$ and 2.05% at $85^\circ$. The partial lower
bounds from bracketed roots are much smaller than either upper and
leave room for further improvements. Cases 7 and 8 at $n=12$ and
the same inclinations now have complete original functional bounds,
raising the total to 11 cases. The per-case ledger gives a geometric
interval, relative radius, original main functional upper and, when
available, original whole-shell functional upper for each of the 103
finite records. The relative geometric radius is below 1% in one
case and below 10% in eleven cases. These statistics concern the
inherited geometric intervals. [Low-order proof](low_order_midpoint.md) ·
[Per-case precision](case_precision.md)

## Manuscript checks

- The finite methods manuscript includes representative original-label
  covers, complete replayable positive complement charges, and the
  quantitative effects and limits of the direct-source computation.
  The admitted scope is a method and representative finite certificates.
  A tighter empirical source fraction at the benchmark requires
  extending the improved phase enclosure over larger error weights.
- The theory manuscript includes the uniform parameter domain,
  leading coefficients, support and tail dependencies, and a
  reproducible constant and threshold chain. The error at the
  currently certified spin cutoff has different uses from the
  finite benchmark estimate. The joint slope ratio under event
  recentering is the leading remaining target for the stated family.

[Finite methods manuscript](finite_methods_draft.md) ·
[Limit manuscript](theory_draft.md) ·
[Internal replay](results/audit.json)
