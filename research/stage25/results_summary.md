# Stage 25 results

The physical setup is the inherited finite-radius photon shell, with
source radius 10, observer radius 30 and $0<w\le0.01$. The uniform
theorems concern the critical family $i=i_*+\kappa^{2/3}\nu$,
$|\nu|\le1$, $1\le n\kappa^{1/3}\le6$. External review is deferred.

| Observable and target | Amplitude for the relative $\kappa^{1/6}$ bound | Conservative $\kappa_0$ | Upper at threshold |
|---|---:|---:|---:|
| Geometry, midpoint mass and original functional, 10% | 136 | $1.1041952254\times10^{-20}$ | 9.420% |
| Geometry, midpoint mass and original functional, 1% | 27 | $1.9237702893\times10^{-21}$ | 0.953% |
| Actual circular-cap area, 25% | 18090543 | $2.7845449412\times10^{-48}$ | 21.458% |
| Actual circular-cap area, 10% | 10782928 | $6.2131595868\times10^{-49}$ | 9.961% |
| Actual circular-cap area, 1% | 1738371 | $6.9021968341\times10^{-51}$ | 0.759% |

The relative metric for the original functional divides its absolute
value by the positive geometric leading mass. The actual source error
compares to $p_{0.4}\kappa^2 C(s,\nu)$, with the stage 24 independently
checked polar factor $p_{0.4}\simeq0.03919701704723$ and leading source
coefficient lower $9.4359239951\times10^{-13}$. The source proof uses
the complete combined radial azimuth through one width derivative,
a recentered model speed at each label, the exact event denominator, a
cap-edge sandwich, and a periodic primitive. It pays for every omitted
branch and model label from the positive area tails, including the
separate fixed-far amplitude. Freezing the reference speed removes
the second phase derivative from the cancellation estimate. See
[the source proof](source_proof.md) and [the separate assembly](results/source_window.json).

A positive radial clock moment raises the model prefactor from 0.07641
to more than 0.14394. Controlling relative changes of the model clock
during root recentering removes a second division by a small clock
lower bound. The 10% geometric threshold improves by more than
$2.40\times10^9$, retaining the radius-10 tail and its certified rate.
The finite family of searches certifies feasible affine growth laws.
At the 10% geometry row, the same-point relative clock charge is
below 0.003387 and the integrated tail charge below 0.009934.
At the 10% source row the relative azimuth-speed term accounts for
about 67% of the assembled error and the geometric tail about 33%.
These budgets identify which estimates to improve at each threshold.
The source thresholds and even the improved geometric thresholds remain
far below $\kappa=10^{-3}$. See [the geometric proof](geometric_proof.md).

## Finite benchmark and oscillatory pilot

At $\kappa=10^{-3}$, $n=20$, $i=i_*$, an additional 128 adaptive
main-domain splits use independent child roots, cap-edge subdivisions
and a shared-root average kernel. The audit ensures that on all 102
new phase children, the parent average prorated in phase has no effect.
For fixed label splits the phase integrals can use the parent bound
per unit label length. The stage 24 trace/geometry and convexity results
remain the current geometric benchmark.

| Quantity | Certified enclosure or upper |
|---|---:|
| Main original BV upper | $9.9410097743\times10^{-11}$ sr |
| Main azimuth average | $[5.4539858115,7.0120348053]\times10^{-10}$ sr |
| Inherited complete complement discrepancy upper | $2.2659540016\times10^{-17}$ sr |
| Residual geometric fee, included in the complement | $8.3750972744\times10^{-25}$ sr |
| Actual full-shell source fraction | $[2.770865\%,5.020005\%]$ |

The actual source interval remains wide. On one narrow label strip,
$159/64\le Z\le159/64+2^{-16}$, direct integration with 685 complete
sign/phase leaves gives $[1.8095143596,2.0682453071]\times10^{-15}$ sr.
The resulting width $2.588\times10^{-16}$ sr falls below the certified
local symmetric BV floor $4.425\times10^{-16}$ sr. It improves the
inherited local cap enclosure width by about 75%. Its influence on the
whole-shell interval is small because the strip is narrow.

For the direct pilot, the radial value integral depends monotonically
on its positive quartic coefficients, the turning radius and horizon
parameter. Lower and upper combinations of their scalar endpoints
avoid evaluating the entire complex integral with wide correlated
parameters. The radial factor $(2y+c)/(y^2-\kappa^2)$ is positive and
decreases in $y$ throughout the trial domain, where $c=2-a\ell$,
$y>\kappa$, and $y>|c|$. Its derivative has numerator
$-2(y^2+cy+\kappa^2)$. Both finite endpoints decrease as the
turning radius increases. The angular part uses a complemented
observer amplitude. Twelve point comparisons with the independent
separated elliptic pole formula pass. The coarse pilot shows that
label uncertainty can obscure the periodic cap bands even when phase
is finely partitioned. The first attempted whole-box complex integral
was nonfinite, motivating the scalar endpoint enclosure.

## Representative low orders

Cases 0 and 1 have $n=7$ and inclinations $75^\circ,85^\circ$, outside
the quantitative critical family. At $x\in[0.8,0.85]$, the physical
complement has complete phase coverage with an inactive upper width
cutoff on that patch. The two geometric enclosures are approximately
$[5.33149,6.27596]\times10^{-9}$ sr and
$[5.08956,5.98848]\times10^{-9}$ sr respectively. At two small inner
complement intervals per case, the phase at $w=0.01$ is below the
order band for both signs. Those probes do not establish global
inner cutoff inactivity. The native reference label remains
$\log(x/\epsilon)$, with $x$ used only to integrate a positive
geometric mass. The results prove that the outer complement is
nonempty. They do not quantify its full midpoint trace or its effect
on the whole-shell functional. Seven full shells and all 103
declared physical mains retain their inherited certificates.

The [finite methods draft](finite_methods_draft.md) now includes the
direct pilot and low-order support evidence. The [theory draft](theory_draft.md)
states the geometric and source theorems and their separate completion
criteria. The main open practical question is whether crossing
localization in azimuth and shared-root bounds can scale the direct
pilot to substantial portions of the main. The major analytic
limitation is the threshold set by conservative core perturbation
constants, especially the full phase comparison for the source.
