# Reproduction notes for the revised manuscript, supplement 1.4

Run the following commands in the unpacked directory containing `manifest.json` with Python 3.12 in a virtual environment. The last three commands perform the longer numerical replays. Each command verifies the archive manifest first. Results go to `replay-output/` unless a different directory is selected with `--output DIR`.

```sh
python -m pip install -r reproducibility/requirements.txt
python reproducibility/replay.py finite
python reproducibility/replay.py table-ii
python reproducibility/replay.py audit
python reproducibility/replay.py edge --all-spins --window
python reproducibility/replay.py cap
python reproducibility/replay.py harmonics
```

Figures 1 through 5 and Tables I and II belong to the article. Figures S1 and S2 and Tables S1 through S5 belong to the Supplemental Material (SM). The older command name `table-ii` now reproduces SM Table S1. The historical notes preserve the numbering of their original drafts.

The portable archive contains the source code, coefficient and cell files, analytic notes, and archived outputs used by the replay commands. The original ray integrations used Python 3.12.14 on Linux x86-64, python-flint 0.8.0 with FLINT 3.3.1, and one thread per BLAS process. The resolved Python dependencies and fixed scene and sampling inputs are listed in `requirements.txt` and `settings.json`. Paths in these notes are relative to the archive root. The `audit` command runs the structural and numerical checks and renders the figures from the archived tables. On another platform the numerical outputs and serialized ball radii can differ in their last digits. The moving-edge replays check containment in the outward-rounded endpoints printed in the paper. The legacy `cap` replay checks agreement with the mixed-precision interval in version 1.2. The current cap enclosures use separate interval and fixed-point calculations.

The linked research notes retain the assumptions and conclusions of their original stages. Some refer to additional background records in the [full historical repository](https://github.com/renqipan/kerr-photon-shell-research/tree/53c860d6d3dad5e6867effdee8195bee83432133/research). The commands above use the fixed inputs in this supplement.

## Model predictions and ray areas

The `table-ii` replay calls [the predictor program](../research/stage34/reproduce.py) on the 36 scenes in [the area data](../research/stage34/results/geometry.json). It recomputes each applicable model using the original ray area as denominator. The four Table S1 rows in `table-ii.csv` report $100(G_{\rm pred}/G_{\rm ray}-1)$ in percent. The ray refinement column is the fractional change between the two finest recorded ray integrations. The predictor refinement column is the largest fractional change under separate refinement of the three predictions. The full list in `table-ii-predictions.json` uses fractional errors throughout. The archived ray computations and historical timings remain unchanged.

For the fixed-spin logarithmic approximation let $x_-$ and $x_+$ be the two spherical visibility endpoints at the actual spin and inclination. We integrate with

$$
\log(x/x_-)=\log(x_+/x_-)\sin^2 u,\qquad 0\le u\le \pi/2.
$$

This chart resolves the shrinking $x=O(b^2)$ region at ordinary inclinations. The observer potential is evaluated by a divided difference from the nearer endpoint in $u$. We split at detected crossings of the width ceiling $w=0.01$ and use 192 and 384 Gauss nodes per interval. The leading and shifted predictions use 220 and 440 nodes in the critical layer, or 360 and 720 at ordinary inclinations. The replay checks a relative refinement threshold of $10^{-9}$ and verifies the four printed fixed-spin percentages. These are quadrature diagnostics. In particular, for $i=60^\circ$, $\kappa=10^{-7}$ and $n=431$, the fixed-spin area is $3.61658786\times10^{-18}\,{\rm sr}$ and the relative error is $+8.88\%$. The earlier single 220-node integration in $x=x_-+(x_+-x_-)\sin^2u$ gave $+16.41\%$ because it undersampled the inner region.

The `audit` command includes `table-ii` and regenerates [Fig. 2](../research/stage45/figures.py) from the model and saved ray quadratures, together with the other six figures. The stored refinement values on the ray samples do not include model quadrature error.

## Finite-order calculations in version 1.4

The `finite` command is part of `audit`. It uses the archived certificates and raw sample moments. It does not redo the full grid of physical rays, classify every cap cell, or generate new scrambles. The links below give the separate regeneration commands. The new replay was tested with Python 3.12.14 and the pinned packages on macOS. Use a fresh copy for runs that regenerate inputs.

- **Figure 4 and Appendix G.** Reassemble the [order-20](../research/stage54/fixed_s_cap.md) and [order-93](../research/stage55/exact_order_93.md) bounds at exact $s=2$, checking both denominators and numerators. The [turnover window](../research/stage56/contrasts.md) uses independent uniform field errors over $|\nu+14|\le2^{-26}$. This is a sixth inclination test at order 20 only. The [angular regression](../research/stage56/check_flow.py) compares turn counts and vectors. It is separate from the proof of regularity.
- **Time distribution and Appendix H.** The [independent phase boundaries](../research/stage46/validation/validation.md) supply Fig. 5(a), including the high orders where the exponential width is kept logarithmically. Check the [single-order reduction](../research/stage49/uniform_bound.md), [three-order rectangle](../research/stage52/scaling.md), [302 intervals of orders](../research/stage57/order_range.md), [small-parameter expansion](../research/stage57/small_tau.md) and [finite obstruction](../research/stage57/critical_path.md). The reference grid in Table S2 measures a different approximation. The corrected-law error bounds hold for all real thresholds.
- **Table II.** The [annulus analysis](../research/stage47/disk_sampling.md) pools moments before division, deletes complete scrambles and uses marginal Student half-widths. It checks the effects of radial resolution and longitude selection separately. The [table exporter](../research/stage59/table_disk.py) reads the recomputed estimates, writes `table-disk.csv`, and checks the full and half transmission comparisons against the directed bounds for the inner annulus. The finite area column of the paper uses the `area_value` field. The two magnitudes use `c1_abs_value` and `c2_abs_value`.
- **Figure 5(b,c) and Appendix I.** Check the [annulus coefficients](../research/stage53/second_correction.md), [window bound](../research/stage58/enclosure.md) and [physical reduction](../research/stage58/physical.md). The [three-order exponent intervals](../research/stage58/results.md) use the enclosed physical phases. A separate experiment uses five different orders and 16 randomizations. The [plotter](../research/stage60/rates.py) uses both sets without mixing their uncertainties.

## Additional checks for version 1.4

The figure names and their order are in `settings.json`. The [geometry drawing](../research/stage43/figures.py) has moved from SM Fig. S1 to Fig. 1. The strip and crossover plots become SM Figs. S1 and S2. The historical figure routine also writes an earlier timing plot. In `audit` the current Fig. 3 replaces it before the file check. The filename `table-disk.csv` is independent of the printed table number.

| Output | Calculation and scope |
| --- | --- |
| `controls.json` | [Two charts](../research/stage60/controls.py) for SM Table S1, same spherical integrand and ray denominator at 220, 440, 880 and 1760 nodes. This additional check runs under `audit`. |
| `timing.json` | [Cutoff integrals and interval sums](../research/stage60/timing.py) for Fig. 3 and Table S4. Compare two quadratures at each of $I_e$ and 8. Recombine unrounded costs on each of 302 intervals, scaling by its upper order to the power $4/3$. |
| `cap.json` | [Absolute and fractional areas](../research/stage60/cap.py) for Fig. 4. Ratios use opposite interval endpoints. The three longitude means use a separate numerical quadrature on the inner sheet. |
| `disk.json` | [Inner-annulus bounds](../research/stage60/disk.py) for Table II, Fig. 5 and Table S5. Recompute the adjacent physical slopes, the eight edge heights and the five-order slope of $h_e$. Fitted phase slopes use the stored sampling results. |

For fresh calculations of the numerical tests and interval constants, run the following from the archive root. The last command repeats the complete 264-bit calculation for the continuous parameter window. All commands keep the published inputs intact.

~~~sh
mkdir -p replay-output
python research/stage46/validation/direct.py --output replay-output/direct.json
python research/stage46/validation/quartic.py --output replay-output/quartic.json
python research/stage58/mean.py --output replay-output/mean.json
python research/stage58/oscillation.py --output replay-output/oscillation.json
python research/stage58/bounds.py --directory replay-output
python research/stage57/certify_range.py --workers 3 --check
~~~

## Critical benchmark and historical mixed-precision comparison

The benchmark is case 17 with $\kappa=10^{-3}$, $n=20$, and $i=i_*$, an angular mask centered at latitude and longitude zero on the sphere $R_s=10$, and a ZAMO sky at $R_o=30$. The cap angular radius is $0.4$ rad. The ray family has $0<w\leq0.01$.

The package includes the canonical 32,768 main-chart strips on $0\leq Z\leq24$, with $Z=\sqrt{\Theta_i}/b$, the 98,304 strict phase exclusions outside the verified width rectangles, and the 256 positive outer tail boxes. `research/stage43/audit.py --raw` checks stored inequalities, consecutive label boundaries, and area sums. The computational definitions are in `research/stage11/event_charts.py` and `research/stage11/fold_geometry.py`. The additional coverage replay checks the dyadic partition of the variation cells, the stored root-trial inequalities, the radial coverage indices, and the separated derivative lower witnesses where available. It recomputes the latitude-support guard used by the cap classifier. The outer geometric area charge is less than $2.997\times10^{-16}$ sr.

The `cap` command rebuilds the entire direct cap calculation on $0\leq Z\leq8$, with eight label strips per unit for each sign, using the supplied canonical width brackets. It projects each bracket in the turning-displacement coordinate and verifies the fold root and its connection to the canonical chart. It subdivides a patch when the complex continuation or physical branch guards fail and stops with an error if these guards still fail after nine patch subdivisions. Each accepted patch uses 128-bit Arb balls, 15 Chebyshev nodes per axis, and the Bernstein ellipse of parameter four. Polynomial remainders are bounded on the whole real patch. The final dyadic classifier uses depth 14. At that depth it estimates lower and upper occupied volumes by affine-phase clipping with Taylor and latitude margins. The archive lists the resulting 808 patches and their positive integral contributions. See `research/stage44/cap_atlas.py` and `research/stage44/results_summary.md`.

Arb provides rigorous enclosures for the fold root, elliptic integrals, coefficient balls, analytic interpolation remainder, and polar-angle table before conversion. The direct evaluator combines those enclosures with binary64 arithmetic in `research/stage44/cap_atlas.py`. Its margins enter the calculation as follows.

| Step | Error allowance used by the evaluator |
| --- | --- |
| Coefficient conversion and Chebyshev evaluation | Sum the Arb bounds for the differences between the coefficient balls and their binary64 representatives. Add the analytic interpolation remainder and $10^{-10}(1+\sum_{ij}|c_{ij}|)$, then inflate the converted error and derivative bounds by a factor $1+10^{-8}$. |
| Phase-to-angle lookup and longitude reduction | Expand converted table endpoints by $10^{-12}$ rad and pad the scaled lookup indices by $10^{-8}$ before flooring or ceiling. The classifier adds $10^{-9}$ rad to the longitude error after combining the angular-table range and the azimuth allowance. Cell centers and widths use exact dyadic splits. |
| Clipping unresolved cells | Add the polynomial Taylor remainder and angular range to the clipping error. Include a further $10^{-8}$ rad scale allowance in the phase error and a $10^{-8}$ rad clipping pad when dropping an increment below that size. The clipping code also widens the CDF evaluation points and adds an outward $10^{-10}$ allowance to the occupied fraction. |
| Positive sums | Apply $1-10^{-8}$ and $1+10^{-8}$ to the lower and upper patch sums, respectively, in Arb before taking their outward endpoints. |

These margins record the numerical allowances used in the replay. An end-to-end rounding-error analysis of the binary64 polynomial and derivative evaluations, phase reduction, affine clipping, and accumulation remains open. The direct cap classifier therefore supplies a mixed-precision numerical interval. The geometric full-band and moving-edge area enclosures, and the separately computed outer-cap charges, have independent interval bounds.

The 160-bit Arb assembly combines the direct result with the archived variation and azimuth-average boxes from `research/stage25/results/bv_cells.jsonl.gz`. They give an upper cap charge of $8.076\times10^{-12}$ sr on $8\leq Z\leq24$. The cap contribution beyond $Z=24$ is bounded by $2.518\times10^{-17}$ sr from `research/stage19/results/full_cap_budget.json`. Dividing the assembled cap interval by the full geometric area enclosure gives the reported mixed-precision fraction interval $[3.746353\%,4.031630\%]$. The replay recomputes the direct integration and the assembly. The raw audit checks the recorded inequalities and sums underlying the inherited budgets.

## Moving edge

The [additional diagnostics](../research/stage45/diagnostics.py) in `audit` compare the finite-spin and extremal exponents at the same viewing angle and evaluate the variation of the disk harmonics under sampling refinement. See `diagnostics.json` and the [moving-edge derivation](../research/stage37/negative_matching.md#the-exponent-shift-and-the-fixed-angle-rate).

Both `audit` and `edge` recompute the three inherited constants in `width-bounds.json`. The [global width calculation](../research/stage21/global_width.py) uses the [Stage 6 root bound](../research/stage6/全域显式常数与有限参数误差.md) and checks its recorded source hash. The [near-region calculation](../research/stage21/growing_tail.py) verifies the amplitude and rate used in the necessary width inequality at $R_{\min}=64$. The archived constants must be at least as conservative as the recomputed bounds. See the [radial estimates](../research/stage21/quantitative_progress.md#a-global-necessary-physical-width), [sky-area estimate](../research/stage7/全壳屏幕极限与尾部控制.md#2-不要求可见边缘横截的全局面积估计), and [finite-error argument](../research/stage39/finite_error.md). The last note explains which radial and period bounds apply independently of the viewing angle.

The default replay is a Table S3 point at $s=2$, $n=2560$, $\tau_{\rm edge}=0.45$, with $b=2/n$, $\kappa=b^3$, and the inclination set by the moving-edge equation in the paper. Both finite endpoints and the complete bin for each sign are retained. The code brackets the finite visibility edge and performs exactly 92 bisecting steps after validating the bracket signs. It checks 384 near-strip guard cells, computes the scale $\ell_e$ and the finite factor $G_{\rm fe}$ in 264-bit Arb arithmetic, and integrates the positive normalized density on $0\leq u=\sqrt{z_e}\leq5$ in 3200 cells. The near tail advances in factors of 1.02 in $u$ up to the overlap beyond $x=0.09$. From $x=0.09$ to $x=3$, positive radial quotients yield a necessary width on 2910 cells. The near and far tail contributions for the default scene are below $6.662\times10^{-12}G_{\rm fe}$ and $5.710\times10^{-198}G_{\rm fe}$ respectively. They appear separately in the JSON output. The optional window uses 32 cells in $\tau_{\rm edge}$ at each chosen spin and 256 core subintervals per unit $u$. The checked bounds use the inherited analytic width constants in `research/stage21/results/growing_tail.json` and the endpoint-intercept proof in `research/stage39/finite_error.md`.

The replay checks containment against the point intervals $\log(G/{\rm sr})\in[-457.19757,-457.19569]$ and $G/G_{\rm fe}\in[1.00551,1.00740]$. The archive also includes the tighter Stage 39 certificate at the same scene.

## Complex harmonics

The recorded strip coefficients are in `research/stage43/results/strip.json`. Each source profile has separate real and imaginary lists for $m=1,2$. The figure uses the two shifted-window results at central Sobol power 17 for seeds 41 and 73. The power-15 run at seed 41 supplies a resolution comparison. The coordinate $u=\sqrt{z_e}$ has stratum boundaries $(0,0.025,\sqrt{12},6)$, and the side strata use powers $p-5$ and $p-4$ for central power $p$. Each stratum seed is displaced by $101$ times its zero-based index. The strip latitude is uniform on the interval of width $x_e$ centered at the equator. The normalized time phase is $\chi=-\phi_s+(D-D_{\rm c})/2$. The file also records sign and stratum masses, the effect of restricting to the earlier radial window, the root residual, and a comparison under doubling the radial rule at fixed rays. At $n=2560$ the separately rerunnable positive interval bound on the area beyond $z_e=36$ is below $2.28\times10^{-16}G_{\rm fe}$. The other strip tail integrals are floating-point evaluations.

The older two-scramble disk controls are in `research/stage44/results/disk_refinement.json`. The central stratum uses $2^{18}$ points per sign at $n=40960$ and seeds 5081 and 7919. Side strata use powers $p-6$ and $p-5$. The same three strata and seed offsets are used, with emission radius sampled uniformly in $Y(R)$ across each annulus before applying the radial Jacobian and transmission. The power-16 runs and their diagnostics are in `research/stage44/results/disk.json`. For each resolution, the two sign branches use 20 Gauss nodes per radial panel. The scripts contain termination guards for root residual and width range, and record radial-rule, crossing-count and numerical positive-tail diagnostics. The limiting annulus integrals are split at transmission jumps. At zero leading weight no normalized coefficient is defined. The computed time distributions and finite harmonics use floating-point ray integrals and scrambled samples. The sampling and refinement differences are numerical diagnostics. The geometric area enclosures and the specified strip tail use outward enclosure calculations. The historical cap occupation interval also depends on the mixed-precision direct classifier described above.

At $n=40960$ the transparent annulus $[1.24,10]$ with seed 7919 changes from $|c_1^{\rm d}|=0.546578$ to $0.528335$ under refinement. The complex difference has magnitude $0.019004$. Comparing the two fine scrambles alone gives a difference in magnitudes of $0.005224$. The [archived checks](../research/stage44/results/validation.json) track the largest change of a complex coefficient separately from the per-ray phase check.

The phase diagnostic uses the extremal spherical gap kernel evaluated at the finite $x_e$ and the same two radial endpoints. After subtracting the spherical value, the integrand at $u=r-1$ is

$$
\frac{4+x_e+u-2x_e/u}{\sqrt{u^2+(4+2x_e)u+x_e^2}} .
$$

Integrate from $u=x_e$ to each endpoint and subtract the integral at $x_e=0$. At $n=40960$ the two legs shift the gap by about $-0.33435$. With the leading radial-layer shear and the finite sign weights proportional to $e^{-\sigma\gamma_e/2}$, the diagnostic gives phase offsets of about $-0.174$ and $-0.370$ rad for $m=1$ and $m=2$. The corresponding measured offsets are $-0.178$ and $-0.387$ rad. The diagnostic is a finite-parameter comparison using an extremal kernel and the limiting layer shape. Its outputs are included in the audit.
