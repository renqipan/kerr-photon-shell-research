# Stage 28 results

27 November 2026

## Joint speed and uniform cap bound

The model ratio $\mathscr R=\Psi_v/J_v$ uses two positive moments
of the same scaled quartic. The bounds on its log variation are
$1.490$ in log width and $3.831$ in log label. The same-point
errors and the model recentering now enter the speed on the same
ratio, with the explicit polar endpoint added after conversion.
Using only the joint ratio, the 10% cap cutoff advances by
a factor of 4.48. Charging density and speed against the
certified cap occupation gives an overall factor of 14.88.

The family is $|\nu|\le1$, $1\le n\kappa^{1/3}\le6$, with
radii 10 and 30, width $0<w\le0.01$ and a fixed equatorial cap
of angular radius 0.4. The cap error below uses leading term
$\kappa^2p_{0.4}C(s,\nu)$, where
$p_{0.4}\simeq0.03919701704723$. The geometry entries are
inherited from stage 27. The amplitude multiplies
$\kappa^{1/6}$ throughout the corresponding spin interval.

| Quantity | Error target | Amplitude | Conservative cutoff on $\kappa$ |
|---|---:|---:|---:|
| Actual fixed cap | 25% | 182 | $4.3559018552\times10^{-18}$ |
| Actual fixed cap | 10% | 82 | $2.5767571091\times10^{-18}$ |
| Actual fixed cap | 1% | 16 | $4.1649399588\times10^{-20}$ |
| Geometry, midpoint and original functional | 10% | 84 | $2.5767571091\times10^{-18}$ |
| Geometry and midpoint | 10% | 70 | $5.8798524843\times10^{-18}$ |

At the new cap 10% cutoff the relative upper is below 9.602%.
The density term accounts for about 58.4% of the error allocation,
and the speed term for about 28.3%. Recentring dominates the
remaining speed term. The effective spin is still far below the
finite benchmark spin. The affine window rescan retains the
established full-shell tail and support conditions.
[Joint estimate](joint_ratio.md) · [Exact window budgets](results/joint_window.json)

## Wider finite strips

Combining the radial slopes before integration and using a
fixed radial integration variable reduces the transverse slope
interval to below 38% of its old width in six comparison cells.
The phase-direction slope interval is below half its old width.
Four strips of width $1/32$ each give direct intervals about
43–52% narrower than their evaluated BV-plus-average intervals.
The new strips occupy $1/8$ of label length, twice the new length
certified in stage 27, using 6464 point anchors compared with the
8043 additional point anchors in that round.

The newly replaced parts account for about 2.38% of the previous
full-shell source interval width. Recombining all accepted
parts lowers the upper by about $1.9541\times10^{-12}$ sr and
raises the lower by about $1.9983\times10^{-12}$ sr.
The full-shell width improves by **1.121%** relative to stage 27,
and the actual cap fraction is now enclosed by
$[2.789957\%,5.000991\%]$. The finite interval remains wide.

| Independent finite benchmark budget | Value |
|---|---|
| Original main BV upper | $9.9410097743\times10^{-11}$ sr |
| Main azimuth-average interval | $[5.4539858115,7.0120348053]\times10^{-10}$ sr |
| Complete complement cap discrepancy upper | $2.2659540016\times10^{-17}$ sr |
| Included residual geometric charge | $8.3750972744\times10^{-25}$ sr |

[Finite cancellation and strip table](centered_finite_slopes.md) ·
[Exact whole-shell source budget](results/source.json)

## Width branches and matched finite cases

At $85^\circ$ and order seven, both root bands are certified
and separated on label measure at least 1.4094754236 in the
inner fold. The resulting positive inner midpoint mass interval
is $[2.4892120468,3.8300272664]\times10^{-6}$ sr.
The lower is roughly 198 times the preceding partial lower and
the upper is about 20.1% smaller. The whole-shell original
functional upper is $3.5355120163\times10^{-5}$ sr.

The two added order-twenty cases at $75^\circ$ and $85^\circ$
test the same inclinations and spin across orders 7, 12 and 20.
Their full original-functional uppers are
$8.1111683483\times10^{-9}$ sr and
$7.5916021880\times10^{-9}$ sr, respectively. Thirteen cases
now have full original-functional certificates and the other finite
cases retain their recorded main enclosures. The case ledger displays
all 103 geometric intervals and independent relative radii.
[Width branches](midpoint_branches.md) · [103-case ledger](case_precision.md)

## Manuscript checks

- The finite methods draft records representative coverage in the
  original labels, the isolated positive trace and all replayable
  parts of the case assembly. Its error claims include the measured
  whole-shell improvement and the finite interval width.
- The limit draft specifies the critical parameter domain, coefficient,
  uniform rate, absolute constants and the linked proof and window
  records. The remaining effective threshold is driven chiefly by
  the density comparison at the exact shifted width.

[Finite methods draft](finite_methods_draft.md) ·
[Theory draft](theory_draft.md) · [Reproduction audit](results/audit.json)
