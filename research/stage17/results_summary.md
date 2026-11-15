# Stage 17 results

The exact critical benchmark remains $\kappa=10^{-3}$, $n=20$,
$i=i_*$, $R_o=30$, $R_s=10$, $w\le0.01$. The main fold-label
domain is $0\le Z\le24$. Numerical descriptions below are rounded;
the Arb balls and binary witnesses are the actual certificates.

| Quantity | Stage 17 |
|---|---:|
| Original main midpoint functional upper | 4.903282771841e-10 sr |
| Same upper / positive full geometry lower | 3.074456% |
| Reduction from stage 16 | 19.678541% |
| Both-sign complete-phase convexity | $0\le Z\le1.5$ |
| Ordinary-label original functional, $1.7\le x\le2.3$ | 1.124289528135e-24 sr |
| Improvement for the same complementary functional/domain | 1102.529769 times |
| Stationary-safe discrepancy, $1.9\le x\le2.1$ | 8.416184727410e-26 sr |
| Discrepancy improvement from stage 16 | 2.071884 times |
| Azimuth-average interval on that stationary annulus | [6.3140607790e-27, 9.5589123423e-27] sr |
| Reduction in average interval width | 6.187973 times |

The complete main bound uses phase-local Peano curvature weights and
whole-convex-group geometry-minus-midpoint bounds. All 512 canonical
parents retain an exact complete cover; the outer positive charges are
not discarded. There are 11,264
new C3 boxes and 41,984
replayed phase-curvature boxes, including inherited boxes.
The exact midpoint predictor is not recomputed: its approximately
1.66349% complete geometric error bound from stage 16 is retained.
The 3.07446% quantity above is a different, original absolute-functional bound.

The complementary calculation uses 192 radial intervals, 64 phase
intervals per sign, and 384 additional midpoint roots. All
24,960 root boxes pass
strict mean-value existence and uniqueness tests. Its complete
$19\le N\le21$ necessary slab excludes additional branches by
the inherited stage-16 certificate.

The full $1.7\le x\le2.3$ annulus has geometric area approximately
[2.1660468531e-24, 2.7963837151e-24] sr
and azimuth-average interval
[4.1129920506e-26, 6.2840038652e-26] sr.
On $1.9\le x\le2.1$, the actual cap area is indirectly bounded by
[0, 9.3720759616e-26] sr uniformly in source azimuth.
This follows from the average/discrepancy inequalities; it is not direct
integration of the phase-resolved indicator or a full-shell cap certificate.

## Analytic contribution and scope

[The method](methods.md) proves the phase-local Peano inequality with
kernel $K(t)=\tfrac12\min(t,1-t)^2$. Exact rational integration of
this kernel removes a substantial all-phase supremum overestimate.
[The transport note](label_transport.md) supplies an explicit counterexample
to invariance of the absolute midpoint functional under phase-dependent
relabeling, and a quantitative $BV$ transport-error inequality.
Thus the fold-label main and ordinary-label complementary functionals
are reported separately. A single full-shell original functional still
requires certified chart-transition and far-region control.

The stage-16 uniform geometric/finite-cap power-remainder proof draft
is retained with its inherited assumptions. This stage supplies neither
an effective exponent nor a useful uniform amplitude. The complete
103-case geometry grid is also retained: 53 wide cases and all-103
complete-main curvature certification remain open.

An experimental following-scale time map did not certify its 16 broad
pilot boxes. It is not used in any new bound; the validated fixed-scale
hyperbolic kernel supplies every fresh C3 certificate.

## Verification

The audit replays every new uniform root, phase enclosure, and
70,948 exact rational Peano slabs.
It checks all complete C3 partitions and selected expensive jets,
all disjoint chosen parent covers, and convex geometry-minus-midpoint
witnesses. Sixteen independent MP80 critical references and two
independent ordinary midpoint-density references pass, together with
exact Peano normalization checks. These scalar diagnostics do not
replace the interval proof. All 665
stage-16 artifact hashes remain unchanged.

See [validation](results/validation.json), [audit](results/audit.json),
[input inventory](results/input_inventory.json), and
[Chinese reproduction instructions](README.md). Large Peano metadata
is losslessly gzip-compressed; its original JSON bytes are verified
before replacement. Runtime is Python 3.12.14,
python-flint 0.9.0, 160-bit Arb.

![Certified refinements](results/refinement_progress.png)
