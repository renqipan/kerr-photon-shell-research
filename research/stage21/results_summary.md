# Stage 21 results

Completed on 2026-11-16, based on research commit `28b5c97`.
Stages 1–20 remain immutable. Printed inequalities use outward rounding.

## Finite benchmark and source budget

The benchmark is $\kappa=10^{-3}$, $n=20$, $i=i_*$, $R_o=30$,
$R_s=10$, $w\le0.01$, main $0\le Z\le24$.

| Quantity | Certified result |
|---|---:|
| Original main midpoint-functional upper | 2.711480482382e-10 sr |
| Same upper / positive geometry lower | 1.700153e+0% |
| Reduction from stage 20 | approximately 5.373534% |
| Full-shell original midpoint-functional upper | 2.711480867963e-10 sr |
| Full-shell upper / geometry lower | 1.700153e+0% |
| Both-sign complete-phase convex prefix | $Z\le2.48583984375$ |
| Negative-sign convex prefix | $Z\le2.50634765625$ |
| Original main cap BV upper | 1.004495905925e-10 sr |
| BV reduction from stage 20 | approximately 0.509407% |
| Main azimuth-average interval | [5.325776712151e-10, 7.138165815500e-10] sr |
| Full-shell hybrid cap discrepancy upper | 1.004496132520e-10 sr |
| Actual physical source fraction | [2.684750701550e-2, 5.105611505906e-2] |
| Retained complementary cap discrepancy upper | 2.265954001595e-17 sr |
| Retained residual geometric charge | 8.375097274381e-25 sr |

There are 35,328 new sharp C3 boxes, 468 complete sign groups and
68,771 exact rational Peano slabs. All 512 parent covers remain complete
and disjoint. The BV run requests 512 splits; 511 succeed,
one failed split retains its parent, and 28,938 final leaves cover
the full main. All 1,022 new retained child evaluations are replayed.
The source interval remains broad. The complementary benchmark budget
is unchanged; its smallness is not reported as a new total-accuracy gain.
The retained approximately 1.66349% exact-midpoint-predictor certificate
is a separate posterior quantity.

## Physical coverage beyond the benchmark

All 103 declarations are proved contained in their already complete
physical-main atlases. There is no additional uncovered declaration
rounding collar. Existing main overcoverage and old charges are retained.

The two new low-order full-shell original-functional certificates are:

| Case | $n$ | Full-shell upper | Complement area-plus-midpoint charge |
|---:|---:|---:|---:|
| 3 | 7 | 8.398864058444e-5 sr | 1.562577818229e-5 sr |
| 10 | 12 | 1.309323986830e-6 sr | 5.917737232094e-9 sr |

Both have $\kappa=10^{-3}$, $i=i_*$, $R_o=30$, $R_s=10$.
Their bounds are conservative, especially at $n=7$. All 32,768 new
period-aware slope boxes and 2,488 root enclosures are replayed.
They use the same zero-extended, root-summed common-fold original
functional. Positive geometry and isolated midpoint mass charge the
complement; no inverse source-phase velocity or uncharged relabeling
is used. Known complete full-shell original-functional cases are now
3, 10 and 17. The other 100 shell complements remain open, despite
all 103 declared physical mains being complete.

## Mixed coefficients, time and event inversion

A 144-cube interval certificate bounds every mixed radial coefficient
derivative through total order three. It uses exact regular root vector
fields and implicit critical-potential reversion with
$\Theta_u/h\ge8$. Six independent MP80 cases check the mixed orders.

The finite two-leg time includes its differentiated moving endpoints.
Absolute mixed time bounds and the pure-width comparison

$$
|\Lambda_{\rm critical}^{(j)}-\Lambda_{\rm frozen}^{(j)}|
\le\frac wh(T_j\Lambda_\infty+F_j),\qquad j=1,2,3
$$

are explicit; $T_j\le(2.192774,23.720642,275.633667)$.
Mixed finite-parameter differences from the aligned leading model
have not yet been substituted for these absolute bounds.

A global physical inequality gives the necessary event tube
$w\le989157765\,b^4$, $b=\kappa^{1/3}$. It uses the inherited analytic
global radial comparison and a fresh $T\ge\pi/12$ bound, not a
leading-model root proposal. In the reference window $R=64$ and
this $D$, the mixed inverse certificate gives
$-E_v\ge2.065935121281e-4/b$
for $\kappa\le7.132667897999e-21$.
All $|\partial_Z^p\partial_t^q\log w|\le I_{pq}b^q$ through total
degree three, and corresponding width-relative derivatives, have
explicit amplitudes. They are large and do not imply practical-spin
precision. The common domains and denominator bounds are stated in
[the quantitative note](quantitative_progress.md).

## A complete growing-window tail component

For the critical family $1\le nb\le6$, $|\nu|\le1$, the inner
radial tail $x\le b^2/R$ is invisible for $R\ge3$. On
$b^2R^2\le x\le0.1$, a 293-box root graph yields a relative-width
exponential envelope and separately bounds geometric mass and the
isolated midpoint trace. Combining this with the fixed-far tail gives

$$
\frac{\mathcal E_{\rm outside}}{\kappa^2C(s,\nu)}
\le 2.605569e+6
\kappa^{1/6},\qquad
0<\kappa\le 2.8687126243e-95.
$$

Here $R(b)=\log(1/b)/c$, $c\ge1.1338110441053$.
The high-width complement is empty by the global necessary tube,
and every uncharged event is proved inside the common analytic
window. The same geometric tail also controls bounded circular-cap
and azimuth-average weights. This normalization is by the geometric
model coefficient, not by an asserted finite-source leading term.

The threshold is exceptionally small. The relative tail upper at its
threshold is at most
4.558798164293e-10.
Using the decreasing polynomial-exponential envelope improves the
power amplitude by more than eleven orders compared with a global
polynomial majorant. This closes a genuine growing-window tail input;
it **does not close the full-shell leading-coefficient remainder**.
Finite-spin critical recentering, aligned mixed model differences and
the final coefficient expansion error remain open. The full-shell
relative $\kappa^{1/6}$ target therefore stays conditional.

## Verification and paper scope

All new root, BV, Peano, partition and selected-cover obligations are
checked. Expensive sharp C3 integrals have 36 deterministic spot
replays; they are not all re-integrated by the audit. There are 18
independent MP80 cases: six mixed roots, four finite-time/inverse
slopes, four intermediate tails and four new finite-shell densities.
The earlier 103 physical-main proofs are immutable inputs.

See [audit](results/audit.json), [validation](results/validation.json),
[finite methods](methods.md), [quantitative proof](quantitative_progress.md),
[paper scope and dependencies](paper_scope.md),
[Chinese reproduction instructions](README.md) and
[input inventory](results/input_inventory.json). Peano metadata are
packed losslessly. Early failed logs are diagnostic history and are
not passing inputs. Independent mathematical review and a literature
novelty review are still required before manuscript claims are finalized.

![Research progress](results/research_progress.png)
