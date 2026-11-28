# PRD research roadmap — remaining work after Stage 27

**Target manuscript:** Nonuniform Near-Extremal Limits of High-Order Kerr Photon Rings: Critical Inclination, Scaling Laws, and Source Selection

**Target journal:** Physical Review D (PRD).  
**Baseline:** 2026-11-27, Stage 27, commit [2a719689](https://github.com/renqipan/kerr-photon-shell-research/commit/2a7196899773fe8d44d70eee878d2e4fdb323020).  
**Status:** Research plan, not a proof, completed manuscript, or guarantee of publication.

## 1. Scientific objective and scope

Develop a physically interpretable and mathematically controlled joint limit of high-order Kerr null-geodesic lensing as extremality is approached. The central question is how degenerating radial instability, discrete polar turning events, and the observer's visibility fold jointly determine screen solid angles and finite-source selection. Demonstrate what the new limit predicts that fixed-spin strong-deflection theory does not.

Prioritize one coherent PRD paper rather than two overlapping papers or an indefinite sequence of interval refinements. Keep detailed certificates and technical midpoint estimates in appendices or supplementary material. Distinguish exact identities, established literature, internally proved results, numerical evidence, and open conjectures.

Notation: $M=E=1$ unless restored explicitly; $\kappa=\sqrt{1-a^2/M^2}$, $b=\kappa^{1/3}$, $x=r_c/M-1$, $X=x/b^2$, $s=nb$, $\nu=(i-i_*)/b^2$. Here $n$ counts the repository's polar turning events, not automatically azimuthal windings, equatorial crossings, or the image order of another paper. The existing model uses a common outward-normal scattering band $0<w\le0.01$ with $q_c\ge0$, source radius $10M$, observer radius $30M$, and a finite-distance ZAMO screen.

## 2. Baseline: preserve and reuse existing results

| Existing result | Evidence / status |
|---|---|
| Critical photon-shell geometry, symplectic measure, exact scattering potentials and finite endpoint maps | Stages 1–7; standard Kerr identities and prior literature must be attributed |
| Transition scale $x\sim\kappa^{2/3}$, joint variable $n\kappa^{1/3}$ | Established internally; physical explanation and literature distinction need consolidation |
| Cumulative screen area: ordinary visible inclination $\kappa^2$, critical layer $\kappa^{5/3}$; fixed subcritical inclination superalgebraically suppressed | [Stage 7](research/stage7/全壳屏幕极限与尾部控制.md), internally derived |
| Single-order area: ordinary inclination $\kappa^{7/3}$ (scope to audit), critical layer $\kappa^2$ | [Stage 8](research/stage8/整数单阶、误差界与完成范围.md), [Stage 23](research/stage23/closure_proof.md), [Stage 27](research/stage27/theory_draft.md) |
| Critical-family full-shell geometric limit $G_n/\kappa^2\to C(s,\nu)$, $1\le s\le6$, $|\nu|\le1$ | Internal explicit relative $O(\kappa^{1/6})$ proof chain; external review outstanding |
| Static equatorial cap, angular radius 0.4: $A_{\rm cap}/G_n\to p_{0.4}\simeq0.03919701704723$ | [Stage 24](research/stage24/source_limit.md), Stages 25–27; internal proof for this specific source |
| 103 finite geometric enclosures; 11 complete original-functional shells | [Per-case ledger](research/stage27/case_precision.md); only one geometric relative radius below 1%, eleven below 10% |
| Critical benchmark $\kappa=10^{-3},n=20,i=i_*$ | $G\in[1.5948455858,1.6095650373]\times10^{-8}$ sr, relative radius 0.45935%; original functional upper $2.4741641055\times10^{-10}$ sr |
| Finite cap fraction at benchmark | $[2.777541\%,5.013243\%]$, still broad; not a high-precision verification of 3.9197% |
| Stage 27 explicit error cutoffs | Geometric/midpoint 10%: $\kappa\le5.8798524843\times10^{-18}$; actual cap 10%: $\kappa\le1.7317228272\times10^{-19}$; not practical-spin error guarantees |
| Internal computational audit | [Stage 27 audit](research/stage27/results/audit.json), [reproduction](research/stage27/README.md); not external mathematical verification |

Existing manuscripts: [theory draft](research/stage27/theory_draft.md), [finite methods draft](research/stage27/finite_methods_draft.md), [results summary](research/stage27/results_summary.md). Do not overwrite historical results or claim that the 103 cases share the benchmark accuracy.

## 3. Work packages (ordered by scientific dependency)

P0 = required for the central paper. P1 = high-value addition, conditional on scope and evidence. P2 = optional technical refinement. Work package numbers are not mandatory research-round numbers.

### WP0 — Novelty and literature audit (P0; first gate)

- [ ] Retrieve full texts, including the latest versions, of the priority references below. Record author, version, date, exact section/equation, observable, limiting variables, assumptions, and overlap with each candidate theorem.
- [ ] Search arXiv and INSPIRE-HEP for near-extremal Kerr photon shell, degenerate radial instability, critical inclination/NHEKline, uniform strong deflection, high-order subring measure, polar turning count, source averaging, and photon-return crossover. Search references and citing papers; repeat before submission.
- [ ] Establish a claim-by-claim novelty matrix for (a) joint single-order screen area, (b) inclination crossover and matching, (c) polar/azimuth/time joint distributions, and (d) source selection. If an equivalent result exists, attribute it and narrow or replace the claim.
- [ ] Map the project's polar event count and normal-band convention to each relevant paper's image labels and impact-parameter offsets.

**Priority references / comparison targets**

1. Pan & He, [A general method for solving light-like geodesics, arXiv:2306.04253](https://arxiv.org/abs/2306.04253) — parent geodesic method; distinguish the extension.
2. Gralla, Lupsasca & Strominger, [Observational Signature of High Spin at the Event Horizon Telescope, arXiv:1710.11112](https://arxiv.org/abs/1710.11112) — critical inclination, NHEKline, near-extremal lensing.
3. Gralla & Lupsasca, [Lensing by Kerr Black Holes, arXiv:1910.12873](https://arxiv.org/abs/1910.12873) and [Null Geodesics of the Kerr Exterior, arXiv:1910.12881](https://arxiv.org/abs/1910.12881) — exact integrals, radial classification, fixed-spin critical parameters.
4. Johnson et al., [Universal Interferometric Signatures of a Black Hole's Photon Ring, arXiv:1907.04329](https://arxiv.org/abs/1907.04329) — standard subring hierarchy and observables.
5. Hadar et al., [Holography of the Photon Ring, arXiv:2205.05064](https://arxiv.org/abs/2205.05064) — phase-space structure and near-critical dynamics.
6. Shir & Hadar, [The symplectic geometry of the black hole photon shell, arXiv:2510.23753](https://arxiv.org/abs/2510.23753) — radial density of states, thickening, near-extremal bifurcation. Distinguish intrinsic shell volume from conditional scattering and screen measures.
7. Chowdhury, [Uniform Strong-Deflection Lensing in Near-Extremal Kerr, arXiv:2610.02900](https://arxiv.org/abs/2610.02900) — abstract confirms prograde equatorial joint limit, crossover order $\kappa^{-1}$, subleading correction and time-delay law. Full-text equation comparison remains open.
8. [arXiv:2610.21848](https://arxiv.org/abs/2610.21848) — previously identified lead on photon-return/polar-focusing crossovers; verify bibliographic identity and retrieve full text before relying on it.
9. Paugnat et al., [Photon ring test of the Kerr hypothesis: Variation in the ring shape, arXiv:2206.02781](https://arxiv.org/abs/2206.02781) — source dependence and observable limitations.

**Deliverables:** literature matrix, bibliography, and a one-page novelty statement identifying at least one substantial defensible result. No novelty assertion based solely on title or abstract. If overlap invalidates the core claim, stop and revise the research question before costly calculations.

### WP1 — Radial normal form and physical scaling mechanism (P0)

- [ ] Consolidate the exact Kerr radial potential and near-critical normal form; reproduce the identity $\mathcal R''(r_c)/2=4r_c(x+\kappa^2/x^2)$ in $M=E=1$ units.
- [ ] Derive the leading minimum at $x\simeq2^{1/3}\kappa^{2/3}$ and $\lambda_r\propto\kappa^{1/3}$; include the $r_c$ and polar-period factors in comparisons to the actual Lyapunov exponent per polar half-period.
- [ ] Establish the normal-band scaling $w=b^4\delta$ and the event inverse/Jacobian directly from the exact potentials. Explain the four powers of $\kappa$ via radial measure, visibility fold, and single-event width.
- [ ] Relate the normal form to fixed-spin $\gamma,\delta,\tau$ conventions and demonstrate where the fixed-spin expansion fails to be uniform. Do not present standard orbit identities as new.
- [ ] Check that the high-order band lies within the declared physical domain; test robustness to changing the auxiliary band cutoff and distinguish contributions of other geodesic branches.

**Acceptance:** short derivation with consistent definitions, an analytic/numerical check of the instability minimum, and a physical explanation of cumulative vs single-order exponents.

### WP2 — Critical-inclination crossover and matching (P0; highest new-theory priority)

Define $\Theta_*(i)=3+\cos^2 i-4\cot^2 i$, $i_*=\arccos\sqrt{2\sqrt3-3}$, and $V_\nu(X)=8X-4/X^2+c_i\nu$, with $c_i=\Theta_*'(i_*)$. The Stage 27 coefficient can be evaluated using the fold label $Z=\sqrt{V_\nu(X)}$ and width root $J_0(X,\delta_s)=s$.

- [x] Derive a transparent integral representation of $C(s,\nu)$, including all positive branch factors and its relation to the derivative of the cumulative coefficient. Verify $C>0$, smoothness/continuity as appropriate, and numerical conditioning.
- [x] Compute $C(s,\nu)$ over a wider range of $s>0$ and both signs of $\nu$; distinguish exploratory evaluation of the model from the proven uniform domain.
- [x] Prove or disprove the candidate $C(s,\nu)\sim D_+(s)/\sqrt{\nu}$ as $\nu\to+\infty$; determine $D_+$ and match to ordinary-inclination single-order theory. Obtain a common overlap regime for physical $\kappa,\nu$ rather than exchanging limits without justification.
- [x] Determine the asymptotic decay as $\nu\to-\infty$ using the moving visibility edge and radial tail. For fixed subcritical $i$, sharpen the existing superalgebraic bound if possible; do not assert the same rate without a separate matching argument.
- [x] Establish the ordinary-inclination single-order full-shell claim with clearly stated assumptions; the existing cumulative theorem or compact-window result alone does not imply it.
- [ ] Locate the peak/width of the inclination enhancement as a function of $s$; test whether the crossover shape is robust to the observer/source radii and band convention. Vary radii first as numerical robustness tests; only state general theorems if proved.

[Stage 31](research/stage31/README.md) supplies the coefficient, ordinary theorem, and positive-side matching. [Stage 37](research/stage37/README.md) gives the relative moving-subcritical full-shell result, its overlap with the critical coefficient and the fixed-angle rate, and the finite-spin comparison. The unshifted relative overlap is $1\ll-\nu\ll\kappa^{-4/9}$.

**Acceptance:** a two-sided analytic or controlled asymptotic matching result, a heat map and representative slices of the actual $C(s,\nu)$, and quantitative finite-spin comparisons. If one matching side fails, document the obstruction and retain only the proved regime.

### WP3 — Polar order, azimuthal winding, and travel time (P0, bounded scope)

- [x] Starting from the exact separated equations, develop the already available Stage 24 phase expansion $\kappa\Phi_r=\Psi_0(X,\delta)+O(b^2)$ on compact cores. Establish the physical domain and tail needed for any full-shell observable.
- [x] Derive and verify $n_\theta=O(\kappa^{-1/3})$ and $\Delta\phi=O(\kappa^{-1})$ in the transition family, using the actual orbital constants rather than the equatorial orbit.
- [x] Derive the leading coordinate-time function $\kappa\Delta t/M$ with fixed finite endpoints. Investigate cancellation in $\Delta t-2M\Delta\phi$; determine the first nonzero term and its regime, rather than assuming it is finite.
- [x] Compute the conditional pushforward of screen area at $s=nb$ to $\kappa\Delta\phi/(2\pi)$ and $\kappa\Delta t/M$. Do not assume a three-dimensional density exists for a two-dimensional screen.
- [x] Compare with the equatorial strong-deflection return laws after converting conventions. Explain what is common and what is genuinely different.

[Stage 32 derivation and exact-ray checks](research/stage32/README.md). In the moving subcritical layer, Stage 40 proves the exact-order joint screen and propagation lapse law and identifies the scale on which the lowest-order timing center needs correction. The result is geometric. Selection by a localized flash awaits a source-phase argument in the moving layer. [Stage 40 theorem and finite checks](research/stage40/README.md)

**Acceptance:** at least one new leading joint relation with derivation and independent numerical tests. Full joint distributions and subleading cancellation are optional if they do not change the main paper's conclusions.

### WP4 — General finite-source selection (P0 for the chosen title)

For a bounded fixed position weight $f(\theta_s,\phi_s)$, define $A_n[f]=\int_{\Omega_n} f\,d\Omega$. The candidate limiting source functional is
$$
p[f]=\frac{\int_{\theta_-}^{\theta_+}\bar f(\theta)\,\Theta_0(\theta)^{-1/2}\,d\theta}
{\int_{\theta_-}^{\theta_+}\Theta_0(\theta)^{-1/2}\,d\theta},
\quad
\bar f(\theta)=\frac{1}{2\pi}\int_0^{2\pi} f(\theta,\phi)\,d\phi,
\quad
\Theta_0=3+\cos^2\theta-4\cot^2\theta.
$$

- [x] Prove or qualify $A_n[f]/G_n\to p[f]$ as a weak convergence statement for a fixed continuous function on the source sphere; start from the complete single-order phase, positive tails and Stage 24 fast-azimuth proof.
- [x] Check both polar signs, event parity, observer phase, turning-point integrability and uniformity over compact $(s,\nu)$ domains.
- [x] Extend to Lipschitz functions or region indicators with limit-measure-zero boundaries. State clearly what norm/class is used for any quantitative rate; do not assert uniform convergence over all bounded measurable weights.
- [x] Validate normalization $p[1]=1$, reproduce $p_{0.4}$, and evaluate several nontrivial new source examples (off-equator caps, narrower equatorial bands, smooth latitude-dependent or spherical-harmonic weights).
- [x] Verify the actual finite-source integral, without replacing the indicator with its azimuth average. Seek a representative relative enclosure radius below 10% for the cap fraction at the benchmark; if that fails, publish the honest wide interval and explain the limitation.

[Stage 33 theorem and finite examples](research/stage33/README.md). The replayed full-shell benchmark cap interval has relative radius $28.38\%$.

In the moving subcritical layer, Stage 41 proves that fixed boundary-null source patches with positive occupation preserve the normalized leading screen and time law. The proof derives the exact longitude speed in one event bin and identifies an interior latitude resolution scale of order $x_e$ at a fixed radial label. Stage 42 proves a full-shell temporal harmonic law for an equatorial strip of width $c x_e$ with a fixed longitude profile and controls the omitted mass on the shrinking selected scale. [Stage 41 theorem](research/stage41/README.md) · [Stage 42 closeout and figures](research/stage42/README.md)

- [ ] Tighten the benchmark cap fraction to a certified relative enclosure radius below $10\%$.

**Acceptance:** a general-source theorem under explicit assumptions or a clearly limited extension beyond the original cap, with independent finite examples. The theorem must not imply a point source, shrinking/moving source, optical depth, or observed flux without additional proof.

### WP5 — Predictive finite-spin theory and independent numerics (P0)

- [x] Reuse Stage 6–8 data and the 103-case ledger; select a compact set of representative ordinary, critical, and subcritical cases rather than refining all cases.
- [x] Produce actual data-collapse plots for $G_n/\kappa^2$ at fixed $\nu$ and $s=nb$ (use integer $n$ and actual resulting $s$), and $G_n/\kappa^{7/3}$ at fixed ordinary inclination. Suggested $\kappa=10^{-2},10^{-3},10^{-4},10^{-5},10^{-6},10^{-7}$, subject to precision, domain and cost.
- [x] Derive the first nonzero correction to the integrated area, starting from the Stage 8 event-root expansion. Test whether terms of order $b$ cancel upon phase/sign integration and whether logarithmic terms occur. Do not assume a power series or fit a coefficient and call it an analytic prediction.
- [x] Compare fixed-spin strong-deflection, leading joint limit, subleading joint limit (if derived), and exact geodesic integration on the same physical domain. Quantify relative errors and runtime; show where the new model helps and where it does not.
- [x] Explore physically less extreme spins, e.g. $a/M=0.99,0.998,0.999,0.9999,0.99999,0.999999$, where meaningful; report breakdown at low order or outside the scaling region. Do not extrapolate the Stage 27 certified cutoff to these spins.
- [x] Independently integrate screen measure from the original Kerr Hamiltonian or an independently coded exact separated solver. Avoid importing existing root/event and density implementations into the reference calculation. Compare integrated solid angles and source fractions, not only individual rays.
- [x] Report step/precision convergence, conservation of null constraint and constants, event-count checks, branch coverage, and unresolved sampling error. Use adaptive/importance sampling or root-boundary integration to resolve extremely narrow images; naive uniform screen sampling is insufficient.

[Stage 34 proof, independent solver and finite-spin replays](research/stage34/README.md). The exact-order endpoint correction is analytic. The principal geometric benchmark has a prior interval radius below $1\%$, and the independent geometry agrees with it. The independent cap fractions have small refinement spreads. Their full-shell interval remains the Stage 28 enclosure.

- [ ] Enclose the residual finite indicator-crossing error at the benchmark and bring its certified cap fraction radius below $10\%$.

**Acceptance:** reproduce the principal benchmark and at least several new cases with independently controlled numerical error; target <1% numerical error for principal geometric examples and <10% relative uncertainty for selected finite-source examples where feasible. Show convergence trends with error bars and retain disagreements. Subleading analytic correction is P1 if the leading theory plus validated predictions already supports the manuscript.

### WP6 — Conditional phase-space measure (P1)

- [x] Distinguish intrinsic critical-shell symplectic volume, the fixed-energy incoming section's measure, and the observer's solid angle; derive precise flux/section/Jacobian relations rather than identifying them.
- [x] Form the conditional probability measure of rays with exactly $n$ polar events and show concentration on $X=O(1)$ using the existing tail estimates.
- [x] Compare limiting normalized radial distributions under the incoming and screen measures, and explain how a transition region of vanishing unconditioned critical-shell volume can dominate a selected scattering family.

[Stage 35](research/stage35/README.md) gives the exact flux Jacobian and proves full-shell conditional concentration. The ordinary-screen and all-launch incoming laws agree in the limit. The critical screen adds a visible-edge truncation and a strictly decreasing fold weight.

**Acceptance:** a well-defined conditional measure and at least one comparison result; include only if it strengthens the distinction from Shir–Hadar.

### WP7 — Simple radiative observable (P1; optional PRD application)

- [x] Use a fixed-radius, specified emitting surface and timelike source/observer velocities. Compute $g=(-p\cdot u_o)/(-p\cdot u_s)$ and the observed specific flux $\int_{\Omega_n}g^3 I_{\nu_o/g}^{\rm em}\,d\Omega$ (bolometric weight $g^4$).
- [x] Establish when the geometric scaling survives the bounded source/redshift weight; separately handle any singular or moving-source limit.
- [x] Give one physically interpretable example and compare geometric fraction with flux fraction. Do not call the circular-cap fraction a flux or escape probability. Full GRMHD, EHT predictions and optically thick transfer are out of scope.

[Stage 36](research/stage36/README.md) gives the exact endpoint redshift, a thermal benchmark with separate geometric, specific and bolometric fractions, and conditions for bounded moving patterns and a degenerating velocity example. The finite weighted fractions are quadrature estimates.

**Acceptance:** a verified simple weighted example if included. No need to delay a strong geometrical paper for a realistic accretion-flow model.

### WP8 — Proof audit and reproducibility (P0; parallel with WP1–5)

- [x] Reconstruct the central proof from a small dependency graph: exact potential → physical branch and event existence/count → screen Jacobian → compact convergence → complete positive tail → full-shell coefficient → source averaging.
- [x] Audit the [Stage 23 proof](research/stage23/closure_proof.md), [Stage 24 source proof](research/stage24/source_limit.md), Stage 25–27 quantitative improvements, and the Stage 19 correction distinguishing $\Lambda$ from $\Lambda/T$ monotonicity.
- [x] Independently challenge all root-existence, uniqueness, missing-domain and fold assumptions; verify exact integer event phases, phase-dependent labels, midpoint traces, boundary charges, and stationary azimuth points.
- [x] Check all exchanges of limits, derivatives, integrals and unbounded-domain tails. Cumulative convergence does not imply the single-order limit by formal differentiation.
- [x] Verify selected Arb interval certificates, outward rounding and stored hashes. Record the environment, exact command, runtime, tested scope and failures; distinguish complete replay from spot checks.
- [x] Use a fresh independent derivation/reviewer without feeding it the claimed proof first. A second AI review is useful but not a substitute for author/expert mathematical scrutiny. Mark any unsolved lemma conditional, not proved.
- [x] Provide a minimal reproducible figure package, pinned dependencies, data manifest and instructions. Keep large historical archives separate from the manuscript reproduction path.

[Stage 38](research/stage38/README.md) reconstructs the proof chain and records an independent derivation started from the equations. The interval replay report distinguishes freshly recomputed tables, complete saved-box assembly, and spot checks. The six-figure package uses a pinned, manifest-checked snapshot.

- [ ] Obtain author and independent expert review of the central proof and manuscript wording, including the Stage 37 extension.

**Acceptance:** every essential claim has an explicit proof/evidence ledger with assumptions, references, checks and status; no unresolved fatal proof gap. Obtain author review and seek qualified independent expert review before submission.

## 4. Numerical and manuscript figures

| Figure | Required content |
|---|---|
| 1 | Radial instability, transition scale, and schematic screen fold with precise coordinates |
| 2 | Actual normalized screen areas for different $\kappa$ and orders; data collapse with model coefficient |
| 3 | $C(s,\nu)$ heat map and positive/negative inclination crossover/matching |
| 4 | Polar counts vs azimuthal winding and scaled time delay; comparison to relevant literature conventions |
| 5 | General-source selection measure and finite-source examples; include real cap interval |
| 6 | Quantitative error comparison: fixed-spin vs joint limit vs exact calculation |
| Optional | Conditional radial distribution or redshift-weighted flux if WP6/WP7 succeeds |

Every curve must have real computed or analytic data, units, parameter ranges and documented uncertainties. Label schematic figures explicitly. Archive plotting code and raw data.

## 5. PRD manuscript structure and claim gates

1. Introduction: precise literature gap and contributions, no broad priority claims.
2. Kerr geodesic setup: scattering section, polar counting, observer screen, source and units.
3. Degenerate radial instability and joint scaling normal form.
4. Cumulative and single-order limits, including visibility fold and inclination crossover.
5. Polar/azimuth/time relation, if validated.
6. Finite-source selection theorem and examples.
7. Numerical validation and comparison with standard fixed-spin theory.
8. Discussion: physical implications, practical-spin limitations and scope.
9. Appendices: proof details, tail estimates, root/phase completeness, midpoint and interval certificates.

The title is fixed as the working target; check that 'photon rings' is justified for the precisely defined scattering family, and explain its relation to usual subring/lensing-order conventions. If it is not equivalent to standard subrings, qualify the terminology in the paper or narrow the title after author approval.

## 6. Execution and stopping rules

- Start WP0 and WP8 immediately; pursue WP1 and WP2 before expensive broad parameter scans.
- WP3/WP4 follow once the common event and measure definitions are stable. WP5 runs alongside new theoretical work.
- Suggested next milestones: (28) literature/claim ledger and proof audit; (29) normal form and numerical reference; (30) inclination matching; (31) winding/time relation; (32) general-source theorem; (33) finite-spin predictions and error comparison; (34) independent final audit and figure package; (35) manuscript. These are work packages, not quotas; split or merge as scientific needs dictate.
- Limit further optimization of the $\kappa^{1/6}$ constants to work that materially changes a claim or connects to a useful physical regime. If a local certificate improves but the whole-shell scientific uncertainty barely changes, reallocate effort.
- Do not require all remaining 92 original-functional shells to be complete, universal convexity, or a tight interval for every historical case. Select cases by scientific discriminating power.
- Do not expand to Kerr–Newman, Kerr–de Sitter, wave/QNM quantization, holography, or full radiative transfer for this paper.
- If the new theoretical claims are unsupported or already published, narrow the manuscript to demonstrably novel results; do not manufacture novelty by adding computation.

## 7. Submission readiness checklist

- [ ] Full-text literature matrix establishes a defensible new scientific result and proper attribution.
- [ ] The central joint limit is fully stated and independently audited, with physical interpretation and clear counting/measure conventions.
- [ ] Critical-inclination matching or an explicitly delimited, independently verified alternative crossover result is available.
- [ ] At least one meaningful connection of polar order to azimuthal winding/time is validated or removed from the claimed contributions.
- [ ] Source selection extends beyond the original cap or the cap-specific contribution is justified and the manuscript scope adjusted.
- [ ] Independent integrated numerical results, data collapse, and fixed-spin comparison support the main claims.
- [ ] All approximations and practical-spin limitations are explicit; no unproved result is presented as established.
- [ ] Final LaTeX manuscript, bibliography, figures, reproducibility files, author proof review, and applicable APS submission/disclosure requirements are complete.
- [ ] Author approves the final claims and submission.

**Suggested tracking:** maintain a claim ledger and a research log in subsequent stages; each task should link to derivation, code, raw data, validation and remaining gaps. Preserve this roadmap as the baseline and explicitly record any change of scope. A passed internal audit does not imply peer review or guarantee PRD acceptance.
