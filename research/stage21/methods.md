# Stage 21 finite certification and coverage

The numerical benchmark remains $\kappa=10^{-3}$, $n=20$, $i=i_*$,
$R_o=30$, $R_s=10$, $0<w\le0.01$, and $0\le Z\le24$.
Stages 1–20 are immutable. All new records use 160-bit Arb unless an
independent MP80 check is explicitly identified.

## Main functionals and the circular cap

Six largest stage-20 parent charges are refined into one-bin, 64-width
groups. The convex frontier has one-bin groups with 128 log-width boxes
per polar sign. Each group uses the signed near-fold inverse contraction,
the sharp third-order radial time integral and the existing exact
Bernstein/Peano curvature argument. Event-incompatible width boxes can
be removed only by their proved phase ranges. A failed group retains
its complete inherited bound. The 512 parent domains remain covered by
disjoint complete alternatives.

The original midpoint functional is

$$
\mathcal E(\rho)=\sum_{\pm,\,\mathrm{sheets}}\int\!\int_0^1
\left|\frac{\rho(Z,t)+\rho(Z,1-t)}2-\rho(Z,1/2)\right|\,dt\,dZ.
$$

On a sheet, the density sums physical event roots and is extended by zero
outside phase-dependent support. Every new full-shell bound uses this
same definition. The inverse-source-phase BV functional known to diverge
at a source-azimuth stationary point is not extended to the whole shell.

The BV priority queue starts from the complete stage-20 cover and selects
the largest remaining original-integrand uncertainty. Binary label/phase
splits recompute the original BV and azimuth-average integrands; each
child also inherits the valid parent density range scaled by its exact
measure fraction. Failed evaluations retain their parent. The new history
and every retained child are replayed against the immutable stage-20
source. No new analytic cancellation kernel is asserted: the improvement
is from focused subdivision and reuse of valid common parent bounds.

The full benchmark cap budget adds the unchanged stationary-safe
complement, whose discrepancy upper is $2.265954001595\times10^{-17}$ sr
and residual geometric charge is $8.375097274381\times10^{-25}$ sr.
The new main BV term still dominates. The physical source-fraction
interval remains broad and is reported independently of the geometric
midpoint bounds.

## Declaration intervals for all 103 cases

The stage-20 physical-main proofs cover their actual canonical label
endpoints. A fresh comparison with each CSV declaration shows that all
103 declared intervals are already contained. The 45 critical fold
intervals have exact endpoints 0 and 24. The 58 ordinary log intervals
were rounded outward, so exponentiating their certified endpoints
encloses the declared physical radial-label endpoints.

The additional **uncovered declaration-rounding charge is zero**. This
does not delete any old geometric charge: any excess chart coverage
remains inside its already budgeted main. It does not certify shell
complements for all 103 cases. See [the exact inclusion ledger](results/declaration_cover.json).

## Two additional full-shell original functionals

Cases 3 and 10 have $\kappa=10^{-3}$, $\nu=0$ and $n=7,12$ respectively.
Their declared main functional bounds are inherited from the complete
physical atlas. Every complementary physical event is covered by the
ordinary chart $0.45\le x\le2.31$ and an outer chart
$U=\sqrt\Theta\in[0,\sqrt{16.5}]$ on $2.2\le x\le2.7$.
Signed potential derivatives and endpoint signs exclude the remaining
visible outer region. On the near branch, potential monotonicity and
$\Theta(0.45,w)<0.01(24)^2$ show that an event with $x<0.45$ belongs to
the canonical inner main. Thus the complement is contained in this
positive overcover.

For each of 64 tiles in each chart, full-band period bounds and fixed-$x$
radial-time monotonicity enclose every necessary width for
$n-1\le N\le n+1$. Every width slab has 64 subintervals and both sign
derivatives are strictly negative. The entire low/high exterior is
excluded using $\Lambda(w_L)/T_{\max}>n+1$ and
$\Lambda(w_H)/T_{\min}<n-1$. No monotonicity of $N=\Lambda/T$ is assumed.
For the moving outer inverse, the fixed-$x$ time bounds apply on the
entire full-width inverse image, not just at its endpoint positions.

The wide root trials initially gave poor polynomial enclosures. The final
construction uses the already complete necessary-slab slope lower bound.
A uniform event residual at one center width then bounds all phase roots:

$$
|v-v_c|\le\frac{\sup_{\mathrm{label}}|E(v_c)-E_{\mathrm{center}}|
+\Delta t/2}{m},\qquad v=\log w.
$$

The root interval is intersected with the complete necessary slab.
Endpoint existence and strict negative slopes prove uniqueness for all
labels and phases. The screen density and $w/m$ give a positive upper
for the event density. This avoids evaluating a wide radial polynomial
as one interval. Existing narrower passing trials remain valid.

Area is integrated over the complete phase cover; the isolated midpoint
trace is enclosed separately. If $G_c,M_c$ are positive overcovers of
the actual complement masses, zero extension and coarea imply

$$
\mathcal E(\rho_{\rm complement})\le G_c+M_c.
$$

Overlap of the two charts, or with the main, is allowed for these positive
mass upper bounds. It would not justify adding overlapping absolute
functionals. In particular, no phase-dependent reparameterization is
being treated as preserving the absolute functional.

Both new cases have complete 128-tile covers. All 32,768 new period-aware
slope boxes and 2,488 root enclosures are freshly replayed. These are
conservative bounds: case 3 remains especially wide. The known full-shell
original-functional cases are now 3, 10 and the refined benchmark 17;
all 103 declared physical mains remain complete. The other shell
complements are explicitly still open.

## Quantitative scope

[The quantitative note](quantitative_progress.md) supplies mixed radial
coefficient bounds, finite-time critical drift comparison, conditional
window inverse amplitudes, and a uniform radial growing-window tail.
It proves a global necessary width tube and complete growing-window
membership on the stated threshold. It does not close the aligned
mixed finite-parameter model differences or the finite-spin
leading-coefficient expansion error.
The [dependency and paper-scope record](paper_scope.md) separates those
open theorem inputs from the completed finite certificates.
