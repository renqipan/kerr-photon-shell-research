# External mathematical review packet

**Status:** prepared; no external review report has been received.
No reviewer is assigned in the repository and no external message or
submission has been sent. Independent scalar implementations and
internal proof review are recorded separately from external review.

## Material to review

1. [The complete geometric proof](closure_proof.md) and
   [continuous constant certificate](results/polynomial_closure.json).
2. [Recentered C3 composition](recentered_c3.py) and
   [growing inverse C3](growing_inverse.py).
3. [Finite-methods draft](finite_methods_draft.md),
   [audit](results/audit.json) and [scope closure plan](closure_plan.md).
4. Immutable analytic inputs: stage6 physical radial comparison;
   stage18 positive clock moments; stages19–20 prefactors and positive
   model coefficient; stage21 complete physical mass/trace tails;
   stage22 matched-X finite model differences.

## Specific mathematical questions

- Does the repository's physical domain, including $\eta_c\ge0$, match
  the shell claimed in the theorem? Are all event branches accounted for?
- Is the retained coarse-entry guard sufficient for the 1395 width
  bootstrap at every growing window radius? Are the source6 coefficient
  constants and the $p\le3\rho$ conversion applied in their actual domain?
- Do the arbitrary trial-width potential bracket and model levels
  $s\pm1/4$ prove finite root existence for both signs and every phase,
  including the isolated midpoint, without assuming the desired roots?
- Does the fixed-label negative clock slope apply at every candidate
  root, so the downward-crossing uniqueness argument is noncircular?
- Is the common $Z_c$ core truly phase independent? Are additional outer
  branches retained in a nonnegative residual, with all boundary midpoint
  traces included in the positive tail charge?
- Does the Fatou argument derive the same model coefficient tail from
  fixed-window pointwise convergence, without assuming an integrated
  expansion or an unjustified change of the absolute functional's label?
- Are the $R^2b$ and $R^6b^2$ density majorants, common domain guards,
  and exponent absorption valid for the entire growing window, rather
  than extrapolated from three fixed radii?
- Are the recentered mixed C3 base ratios and the inverse Taylor
  denominator estimates correct? These derivative modules are not hidden
  prerequisites of the lower-order geometric remainder theorem.
- Are the finite case labels preserved? In ordinary cases, auxiliary
  fold charts must charge only positive area and fixed-phase mass.
- Are all numerical statements outward, with exhaustive partition/root
  replay distinguished from deterministic spot re-integration of costly
  C3 integrals?
- Are source-weighted flux claims, practical-spin asymptotics, global
  convexity and all 103 small-error claims correctly excluded?

## Review response format

For each issue, identify the source location, the precise assertion,
whether it is accepted, requires clarification or is incorrect, and
the smallest correction or additional estimate needed. A finding that
invalidates a selected theorem reopens that theorem for correction;
the scientific need for further expansion should then be reassessed.

The repository owner should select the reviewer and communication
channel. An actual independent report, its response and any corrections
must be recorded before the status can change to externally reviewed.
