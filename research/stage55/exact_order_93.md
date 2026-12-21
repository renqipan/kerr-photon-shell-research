# Repeating the geometric cap calculation at order 93 and exactly $s=2$

We fix the polar order, choose a rational spin parameter and recompute the observer inclination for each offset,

$$
n=93,\qquad \kappa=\frac{8}{93^3}=\frac8{804357},\qquad
s=n\kappa^{1/3}=2,\qquad i=i_*+\nu\frac{4}{93^2}.
$$

The [previous order-93 test](../stage51/cap_grid.md) used $\kappa=10^{-5}$ and hence $s\simeq2.00362426$. Its interval certificates do not transfer to the new parameter. We keep the ZAMO radius $30M$, the reference sphere radius $10M$ and the equatorial cap of radius $0.4$ radians at longitude zero. Both polar signs contribute. The conditional fraction $f=G_{\rm cap}/G$ divides the cap solid angle by the entire solid angle of the same order. It carries no emission spectrum or redshift weighting.

## Results

**At each of the five tested offsets the normalized cap fraction at order 93 is strictly above its [order-20 enclosure](../stage54/fixed_s_cap.md) at the same scaled order.** The smallest certified separation exceeds $7.14\times10^{-5}$ in absolute fraction and the smallest lower bound on the ratio exceeds $1.00184$. The absolute cap solid angle decreases in every comparison. The increase is in the fraction of the full order subtended by the cap.

For $f_n(\nu)=G_{\rm cap}/G$ the following endpoints are rounded outward. The last column bounds the relative half-width $(U-L)/(U+L)$ of each unrounded order-93 interval.

| $\nu$ | $G_{\rm cap}$ at $n=93$ in sr | $f_{93}$ | $f_{93}/f_{20}$ | Relative half-width |
| ---: | --- | --- | --- | ---: |
| [$-16$](results/certificate_54.json) | $[3.76679,3.82285]\times10^{-19}$ | $[0.03854269,0.03912602]$ | $[1.58862341,1.67930289]$ | $<0.752\%$ |
| [$-8$](results/certificate_55.json) | $[8.44473,8.57308]\times10^{-17}$ | $[0.03867938,0.03927634]$ | $[1.10180816,1.13277682]$ | $<0.766\%$ |
| [$-1/2$](results/certificate_51.json) | $[5.56421,5.68793]\times10^{-14}$ | $[0.03874167,0.03960585]$ | $[1.00375300,1.03004328]$ | $<1.103\%$ |
| [$0$](results/certificate_52.json) | $[7.70176,7.82421]\times10^{-14}$ | $[0.03887225,0.03949351]$ | $[1.00184036,1.02131103]$ | $<0.793\%$ |
| [$+1/2$](results/certificate_53.json) | $[9.51244,9.58803]\times10^{-14}$ | $[0.03903370,0.03934598]$ | $[1.00187420,1.01339390]$ | $<0.399\%$ |

**Within order 93, all ten pairwise inclination differences still contain zero.** The [contrast ledger](results/contrasts.json) separates these tests from the five comparisons across orders. The data do not establish equality, monotonicity, a limiting occupation or a rate of approach. The [independent numerical longitude-average study](../stage54/longitude_mean.md) yields five order-93 total sky areas inside the new denominator enclosures. Its average over rotated cap centers is a separate observable and does not enter any area bound.

The 1,080 signed strips in the direct calculation yield 2,017 analytic patches and 343,724,618 terminal cap cells. The support replay reproduced all 10,240 support rectangles and 31,674 strict exterior exclusions. The radial certificate regenerated identically. Every retained direct strip matched the hash of its uncompressed atlas. The two terminal regressions passed 4,160 comparisons at the order-93 integer scale.

## Fixed-spin radial and support proofs

The [parameter module](spin.py) constructs $\kappa$ and $\kappa^{2/3}$ by rational divisions in Arb. It regenerates the [normalized Stage 11 radial proof](../stage11/time_monotonicity.py) on $1.15\kappa\le x\le3.000001$, $0<w\le0.01$, where $x=r_c/M-1$. The actual physical anchor arc starts above $1.15\kappa$. Indeed $3-x-4(\kappa/x)^2<0$ below that value. The upper endpoint is less than 3 by the same expression. All 512 overlapping $x$ boxes pass, with 39,508 leaves in the turn displacement $p=(r_t-r_c)/M$.

Write $w=p^2\overline W$ on the small positive branch of the width quadratic. At fixed $x$, the validated branch reaches past $w=0.01$ with $p$ increasing in $w$. The proof uses $R=p_{\log w}/p$ and the positive coefficients $A,B,C$ of the radial integrand after removing the simple turning-point factor. The certified lower bounds for $R$, $A_{\log w}/p$ and $B_{\log w}/p$ are positive, and $C_{\log w}=4p_{\log w}>0$. The finite endpoints shrink in the regularized coordinate. Thus $\Lambda$ decreases with $w$ at fixed $x$. The normalized leaves reach $p=0$ so no tiny-width cutoff is imposed. The stored coefficient lower bounds $A/(ph)>2$ and $B/h>2$, with $h=x+(\kappa/x)^2$, also enter the upper reference integral.

For $Z=\sqrt{\Theta_i}/\kappa^{1/3}$ on the near branch we form 1024 [support intervals](support.py) per sign between 0 and 24. Their dyadic edges are shared. The double-precision solver only proposes initial widths and fold centers. Each strip has two dyadic widths $w_l,w_h$ with strict exclusions over the whole exterior. On the low side the event phase exceeds $n+j_\sigma+1/2$, while on the high side it falls below $n+j_\sigma-1/2$, where $j_\sigma$ is one for a positive initial sign and zero otherwise. The [exclusion test](../stage11/outside_strips.py) accounts for the full $x$ drift, period and starting phase on every box. Its radial bound uses only monotonicity at fixed $x$. No unique event-root assumption in the fold chart is needed. Directly bounding the density on each remaining support rectangle also gives a positive whole-strip upper charge.

The [outer cover](outer55.py) verifies invisibility at $2\kappa$ over the whole width range. The strict near-branch increase of $\Theta_i$ in $x$ extends down to the physical anchor edge. Interval endpoint signs bound $x(24,w)$ from below uniformly in $w$. Starting at that lower bound, the remaining cover uses 192 logarithmic $x$ panels up to 3. It certifies invisibility or a necessary width by proving $\Lambda/T<n-1$ above it. Below it the [screen or integrated-fold bound](../stage11/tail_budgets.py) charges the full remaining mass to both upper bounds.

## Direct integration and interval assembly

The [new atlases](patches.py) inherit the [turn projection](../stage54/fixed_s_cap.md), [analyticity checks](../stage48/preclassifier_audit.md) and [physical injectivity proof](../stage48/interval_cap.md). The center longitude is fixed, so the longitude is evaluated on the original physical return. Odd order reverses the sign of the terminal latitude relative to the even-order convention. Equatorial cap membership depends on the squared latitude coordinate, leaving its aperture unchanged. Both exact phase offsets and the order-dependent longitude primitive are retained.

The three tensor polynomials for event coordinate, longitude before the terminal primitive and scaled density use 18 interpolation nodes along each axis, a default Bernstein parameter of 4 and integer scale $2^{35}$. Coefficients outside the degree-seven square are removed only after their absolute sum has been added to the uniform error. Each patch has four equal initial subdivisions in the first parameter. Each subdivision carries its own outward table of 256 terminal angular intervals. The lookup uses convexity of the primitive and concavity of the visible aperture, as in [the order-20 proof](../stage54/fixed_s_cap.md).

The [integer classifier](periodic.py) integrates the [periodic affine occupation](../stage51/cap_grid.md) across all longitude wraps. The phase need not be monotone on the patch. The denominator uses a separate exact-order clip at depth 14, with no aperture restriction. For a fully included dyadic cell the density polynomial's linear term integrates to zero. On partial cells the pointwise density bound is used. All cap fraction integrals use $2^{24}$ directed fractional units and signed 128-bit intermediates with overflow traps.

For the central triplet the cap traversal first uses depth 20 through $Z=10$, followed by depth 16 through $Z=13.5$. The larger offsets use depth 17 through $Z=13.5$. The density multipliers are $10^{12}$ for the triplet, $10^{17}$ at $-16$ and $10^{14}$ at $-8$. The complex majorant uses 24 real panels per radial leg for the triplet. At the wider offsets the much smaller turn displacement requires 96 panels to control the complex radial quotient.

The central calculations initially follow the Stage 51 split direction for $Z<5$. Farther out and on the two wider offsets a modified split direction controls the angular spread in long, thin cells. For a fixed total depth $d$, the code chooses an integer first-coordinate depth $k$ between 2 and $d$ minimizing an upward-rounded estimate

$$
\frac12 H_{zz}2^{-2k}+\frac12 H_{vv}2^{-2(d-k)}
 +4\left(L_{t,z}2^{-k}+L_{t,v}2^{-(d-k)}\right).
$$

Here $H$ bounds the Hessian of the represented longitude and $L_t$ the two slopes of the represented event coordinate. The mixed term would be independent of $k$. Once either depth allocation is exhausted, subsequent splits use the other coordinate. The multiplier four is a mesh choice only. All surviving leaves still use the same outward terminal and periodic area bounds.

Two refinements were chosen after inspecting the first bounds. In the original run $f_{93}(-1/2)$ was already separated from $f_{20}(-1/2)$, but the comparisons at $0$ and $+1/2$ still overlapped. At $0$ we raised the depth on $0\le Z\le3$ to 23 and applied the modified split direction. At $+1/2$ the [replacement atlas](sharper.py) on $0\le Z\le5$ uses depth 22 and the modified direction. It searches for a larger admissible ellipse using $r=6,5,4.5,4.25,4$ in descending order. Both the complex majorant and the tensor error use the same $r$. The uniform analytic error for a majorant $M$ is

$$
\frac{16M}{r^{18}(1-1/r)^2}.
$$

Failure of the enlarged contraction, the physical checks or the branch connection retains the ordinary subdivision procedure. Each new patch repeats the full guard checks, recomputes the coefficients and recomputes all terminal tables. Each refinement replaces the whole corresponding signed strip, and the ledger records the chosen parameters. This choice of resolution uses no sampled decisions or statistical confidence levels.

For a patch factor $d_zd_v/D$ with density scale $D$, the lower and upper positive sums are multiplied by $4d_zd_v/(D\,2^{35}2^{24}2^d)$, with $d$ equal to the relevant traversal depth. The full main strip beyond the direct cut is charged on the upper side, including any straddler. The lower sums take no credit outside the direct range. Add the outer tube charge to both upper sums. The [assembly check](verify55.py) divides positive quantities using opposite interval endpoints. Comparisons at different orders fix $s$ and $\nu$. The spin changes in all five comparisons. The physical displacement $i-i_*$ changes whenever $\nu\ne0$ and remains zero at the center.

## Reproduction

Use Python 3.12 with the [pinned dependencies](../../reproducibility/requirements.txt), assertions enabled and a C++17 compiler supporting signed 128-bit arithmetic and overflow traps. Run from the repository root. The compact replay verifies the support records, the outer panels, all area sums and the contrast ledger. It does not reclassify cap cells. To recompute the radial proof and independently rerun the exterior tests from stored dyadic proposals, use the second and third commands. The final command reruns the terminal regression at the exact integer scale of this calculation.

~~~sh
python3.12 -B research/stage55/verify55.py --check
python3.12 -B research/stage55/spin.py --check
python3.12 -B research/stage55/support.py 51 52 53 54 55 --replay
python3.12 -B research/stage55/terminal55.py
~~~

For full regeneration use a fresh work directory. The published ledgers retain one hash per uncompressed atlas and the integer contributions from every patch. Numerical proposals can differ across platforms.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage55/spin.py
python3.12 -B research/stage55/support.py 51 52 53 54 55
python3.12 -B research/stage55/outer55.py
python3.12 -B research/stage55/patches.py tmp/cap55 --workers 3
python3.12 -B research/stage55/periodic.py tmp/cap55 --cases 51 52 53 --stop 40 --depth 20
python3.12 -B research/stage55/periodic.py tmp/cap55 --cases 51 52 53 --start 40 --stop 80 --depth 20 --tuned
python3.12 -B research/stage55/periodic.py tmp/cap55 --cases 51 52 53 --start 80 --depth 16 --tuned
python3.12 -B research/stage55/periodic.py tmp/cap55 --cases 54 55 --depth 17 --tuned
python3.12 -B research/stage55/periodic.py tmp/cap55 --cases 52 --stop 24 --depth 23 --tuned
python3.12 -B research/stage55/sharper.py tmp/cap55/refined --stop 40 --depth 22 --workers 2
python3.12 -B research/stage55/ledger.py tmp/cap55
python3.12 -B research/stage55/verify55.py
~~~
