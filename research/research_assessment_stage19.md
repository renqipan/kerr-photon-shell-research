# Research assessment after stage 19

Assessment date: 2026-11-15. Latest remote research commit reviewed:
[`376d8add1ea886a7cbc2bc2dd04655a39dd4813c`](https://github.com/renqipan/kerr-photon-shell-research/commit/376d8add1ea886a7cbc2bc2dd04655a39dd4813c),
“Certify critical full-shell midpoint bounds and recover canonical C3 gaps”.
The working checkout matches that research baseline. The 2,445 stage19
manifest hashes were checked without modifying historical research files.
The mathematical assessment below reads the recorded arguments and audit
scopes; it is not an independent re-proof of all Kerr identities or a rerun
of every derivative integral.

## Executive assessment

The finite critical benchmark has crossed an important completion boundary:
its original midpoint functional is now controlled on the entire physical
shell, and all archived C3 gaps in the 103-case atlas have been recovered.
Those are completed tasks and should no longer appear as open milestones.
The explicit critical drift and prefactor estimates also replace several
qualitative inputs by concrete constants.

The remaining central problem is no longer simply more interval refinement.
It is a computable uniform quantitative theorem for continuous parameter
families, with all growing-window and tail estimates, an explicit relative
amplitude, and a valid spin threshold. The conditional $\kappa^{1/6}$
target has not become such a theorem. A core methods/finite-certification
paper can enter proof consolidation and manuscript planning now; completion
of the broader quantitative program still requires substantive analysis.

## What the latest update actually closes

| Research item | Latest certified status | Scope boundary |
|---|---|---|
| Original full-shell midpoint functional | $\mathcal E_{\rm shell}\le3.244714846466\times10^{-10}$ sr, at most 2.034501% of the positive geometric lower bound | one exact critical finite benchmark, not a uniform family |
| Complete-phase convexity | both signs to $Z=2.27490234375$, positive sign to $2.42431640625$ | no assertion of full-main or full-shell convexity |
| Canonical C3 atlas | all 42,166 parent gaps recovered; 53,835 new child strips; 103/103 archived cases complete | physical outside-strip exclusion is a separate obligation |
| Fresh complete physical-main certificates | cases 5 and 38, in addition to the earlier complete benchmark | not all 103 physical domains or full shells |
| Complementary cap discrepancy | at most $2.265954001595\times10^{-17}$ sr | finite benchmark, not an asymptotic tail modulus |
| Critical label drift | explicit first three log-width derivative constants | only the stated small-parameter cube and window conditions |
| Critical period/screen comparisons | explicit zeroth and first-derivative constants | higher mixed derivatives remain open |
| Critical leading coefficient minimum | at least $2.857818926579\times10^{-28}$ for $1\le s\le6$, $|\nu|\le1$ | conservative model-family bound, not a practical finite-spin amplitude |

The full-shell functional uses a common fold label, sums physical roots on
each sheet, and extends densities by zero outside phase-dependent support.
The outer edge is handled by a cancelled fold chart; the turning strip is
charged by both geometric area and isolated midpoint mass through coarea.
This closes the earlier coordinate-transport and far-midpoint-trace gaps
for the finite benchmark. Its extension to uniform growing families remains
a separate problem.

The approximately 1.66349% retained exact midpoint-predictor error is a
different posterior certificate from the 2.034501% original absolute
functional bound. Neither is an error bound for a limiting leading
coefficient. A fixed $n=20$ benchmark is not the joint asymptotic regime
$n\kappa^{1/3}\in[s_0,s_1]$.

## A proof correction matters as much as the smaller numbers

Stage19 identifies and repairs an invalid implication in an earlier
completeness argument: fixed-$x$ monotonicity of radial time $\Lambda$
does not imply monotonicity of $N=\Lambda/T$ when the period varies.
The repair uses full-band upper/lower period bounds, enlarged necessary
event slabs, and fresh negative slopes: 24,576 ordinary and 49,152
outer-fold boxes. The failed inherited period diagnostic is explicitly
retained as a diagnostic rather than a passing input.

This correction strengthens the current result. It also illustrates why a
final proof-chain review remains necessary: a narrow numerical enclosure
cannot repair a missing set-containment or completeness argument. Archived
certificate replay and independent mathematical review serve different
purposes.

The source-phase stationary-point obstruction found in stage15 remains.
The original positive-speed inverse-phase BV expression cannot simply be
made finite over the whole shell. The full-shell midpoint result is a
different functional and does not contradict that obstruction. Actual
source discrepancy should continue to use stationary-safe direct or hybrid
control rather than division by a vanishing phase speed.

## The current error budget changes the priority

The complete physical-shell cap discrepancy upper bound is
$1.026866459351\times10^{-10}$ sr. Its complementary contribution is only
$2.265954001595\times10^{-17}$ sr, approximately $2.2067\times10^{-7}$
of that total. Even eliminating this complementary term entirely would
reduce the current total bound by only that relative amount. Further
complementary tightening is therefore lower priority for finite source
accuracy than the dominant main BV term and main azimuth-average enclosure.

The certified full-source fraction is still roughly
$[0.02665558221,0.05128001498]$, or $[2.66556\%,5.12801\%]$.
It is much broader in relative terms than the geometric benchmark errors.
Thus a percent-level geometric midpoint statement must not be advertised
as percent-level accuracy for the physical finite-cap fraction.

The residual geometric fee $8.375097274381\times10^{-25}$ sr is neither
the complete complement area nor the complete source-discrepancy error.
The ledger keeps these different quantities separate. Their smallness at
one spin does not provide uniform constants as $\kappa\to0$.

## Remaining work, in priority order

### 1. Complete the exact growing-window estimate

Quantify mixed radial derivatives along the drifting critical chart,
higher angular/period and cancelled-screen derivatives, and event-inverse
amplitudes through the orders actually used by the density and phase
arguments. Combine the ordinary normalized C3 estimates of stage18 with
the critical drift and prefactor estimates of stage19. State one common
domain on which every denominator is separated from zero and every
constant is valid. Estimates at fixed ordinary $x$ do not automatically
control the critical moving-$x$ chart.

The first acceptance target is a complete table of certified constants,
window growth and parameter restrictions, rather than another collection
of tested derivative values. In particular, decide which bounds have
polynomial growth and which only have exponential growth. This distinction
controls whether the conditional $1/6$ argument applies.

### 2. Prove uniform tails for the actual target quantity

Promote the finite full-shell construction to the specified continuous
scaled-order and observer families. Bound inner and outer sheets,
turning-strip charges, support boundaries, and the isolated midpoint
trace with the same reference label. For an actual-source theorem, use
the stationary-safe cap discrepancy or hybrid functional and its genuine
geometric tail. Do not reinterpret an area tail as an inverse-phase BV
tail or a midpoint trace bound.

This is the main conceptual bridge between the finite benchmark and a
uniform full-shell rate. A finite interval with a tiny tail is evidence
of a successful method, not a proof of that bridge.

### 3. Turn the proof draft into an effective relative theorem

The desired endpoint should state a positive exponent $\gamma$, a
computable amplitude $K$, and a threshold $\kappa_0$, with explicit
quantifiers over $s=n\kappa^{1/3}$ and the observer family:

$$
\sup_{\substack{s_0\le n\kappa^{1/3}\le s_1\\a\in\mathcal P}}
\left|\frac{\Omega_{\kappa,n}(a)}
{\kappa^\alpha C(n\kappa^{1/3},a)}-1\right|
\le K\kappa^\gamma,\qquad0<\kappa\le\kappa_0.
$$

Here $\alpha=7/3$ for the stated ordinary family and $\alpha=2$ for
the critical family; an actual-cap statement needs the source estimate
as well. The stage16 draft proposes an existential-power route relative
to its analytic inputs. The stage18 review and stage19 quantitative note
do not certify a usable global exponent, amplitude or threshold. All three
effective flags in stage19 remain false. In particular, $\gamma=1/6$
is conditional and should not be reported as an established rate.

Use a conservative nonoptimal exponent first if needed. Sharpen the very
small critical leading lower bound before claiming practical relative
amplitudes. An explicit but enormous $K$ and tiny $\kappa_0$ may complete
an existence theorem while still leaving practical-spin accuracy open.

### 4. Complete physical coverage where the numerical claim requires it

The 103 canonical C3 atlases are complete. Remaining work is physical
outside-strip exclusion, declaration collars and shell complements on the
other cases. Prioritize broad-domain and low-order cases and report the
set of fully completed physical cases explicitly. A finite parameter table
does not certify uniform accuracy on a continuous family.

Requiring every case to reach the same small numerical tolerance is a
separate engineering objective. It need not block a first paper whose
claims are explicitly narrower.

### 5. Consolidate the proof, validation and paper scope

Produce a single dependency graph from exact Kerr coordinates through
root inversion, local estimates, full-shell transport and uniform tails.
Review period bounds, all event components, common labels, zero extension
and turning charges independently. Retain the old failed diagnostics, but
make the final passing inputs unambiguous.

Then identify the central new claim against the literature, consolidate
the relevant scalar/trajectory checks, and write a self-contained theorem
and validation narrative. This assessment does not establish publication
priority or replace independent review. Moving/shrinking sources,
radiative transfer and observational brightness are extensions rather
than prerequisites for the present geometric project.

## How far is completion?

For the finite critical-benchmark methods result, the central construction
is largely closed: complete-shell functional control, transport, turning
charges and archived C3 recovery are in place. It is reasonable to begin
manuscript organization and a dedicated proof review now. Further numerical
improvement from 2.034501% to below 2% is useful but is not a new completion
boundary for the uniform theorem.

For the original effective uniform full-shell power-remainder goal, the
remaining work is a final group of essential quantitative theorems, not
polishing. The mixed-derivative, event-inverse and uniform-tail estimates
must actually close, and their constants must be combined consistently.
That is materially closer than stage15, because the finite full-shell
model and critical constants now exist, but it still has mathematical
research risk. Neither a completion percentage nor a calendar promise is
supported by the archive.

A practical stopping rule is to separate two deliverables: a scoped
core/finite-certification paper after independent proof review, and an
effective uniform-theory result after the constants and tail gates above.
Do not keep treating completed finite-shell or canonical-atlas tasks as
open, and do not make global convexity or uniform percent-level numerical
accuracy unnecessary prerequisites for both deliverables.
