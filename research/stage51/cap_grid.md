# Critical-cap enclosures at two spins and four viewing angles

We keep the equatorial cap of angular radius $0.4$ rad centered at zero longitude, the observer at $30M$ and the emitting sphere at $10M$. Both polar signs are included. Write $i=i_*+\nu\kappa^{2/3}$, $s=n\kappa^{1/3}$ and $f=G_{\rm cap}/G$ for the fraction of the exact polar order subtended by the cap. The [central benchmark](../stage48/interval_cap.md) has $\nu=0$, $\kappa=10^{-3}$ and $n=20$. The new cases are displaced on both sides of the critical inclination at $s=2$ and $s\simeq2.00362426$. The second order is odd. Reflection of the terminal latitude leaves the equatorial cap invariant.

## Results

All numerical endpoints below are rounded outward. The relative half-width is $(U-L)/(U+L)$ for the unrounded enclosure $[L,U]$ of $f$.

| Case | $\kappa$ | $n$ | $\nu$ | $G_{\rm cap}$ in sr | $100 f$ | Relative half-width |
| --- | ---: | ---: | ---: | --- | --- | ---: |
| [16](results/certificate_16.json) | $10^{-3}$ | 20 | $-0.5$ | $[4.36258,4.75174]\times10^{-10}$ | $[3.705641,4.077566]$ | $<4.779\%$ |
| [18](results/certificate_18.json) | $10^{-3}$ | 20 | $+0.5$ | $[7.18415,7.96909]\times10^{-10}$ | $[3.714506,4.147918]$ | $<5.513\%$ |
| [51](results/certificate_51.json) | $10^{-5}$ | 93 | $-0.5$ | $[5.28941,5.98430]\times10^{-14}$ | $[3.675883,4.199245]$ | $<6.646\%$ |
| [53](results/certificate_53.json) | $10^{-5}$ | 93 | $+0.5$ | $[9.09129,10.06952]\times10^{-14}$ | $[3.730089,4.155484]$ | $<5.395\%$ |

**The absolute cap solid angle grows by more than 51% in both comparisons.** For the ratio of the positive-offset area to the negative-offset area at fixed spin and order the [interval divisions](results/ratios.json) give

| $(\kappa,n)$ | $G_{\rm cap}(+)/G_{\rm cap}(-)$ | $G(+)/G(-)$ |
| --- | --- | --- |
| $(10^{-3},20)$ | $[1.51190,1.82670]$ | $[1.63191,1.65968]$ |
| $(10^{-5},93)$ | $[1.51919,1.90372]$ | $[1.68399,1.71027]$ |

The full-order area ratios have disjoint enclosures. Both spin and order change between these comparisons. The four conditional fractions overlap each other and include the limiting occupation near $3.91970\%$. They do not establish a change of the normalized fraction, monotonicity on an inclination interval, or a convergence rate. These are geometric areas with no source spectrum, radiative transfer or flux weighting.

## Coverage and geometric assumptions

The calculation relies on the [Stage 11 canonical charts](../stage11/event_charts.py), their strict excluded boxes, and the fixed-$x$ radial monotonicity and positive-reference estimates. Each case uses 1024 canonical strips per sign on $0\le Z\le24$. The [assembly](assemble.py) checks the physical parameters, exact dyadic labels, root trial margins and derivative signs against these archived inputs. Their identities are recorded in each result. This replay does not reprove the upstream derivative inequalities.

The older coarse charts retained undecided boxes outside the canonical width rectangles. The [exterior recalculation](exterior.py) recenters the fold inversion at the midpoint in both variables. A Newton estimate is only a proposal to the validated interval routine. In all 3098 formerly charged boxes the corresponding new enclosure proves a strict one-sided exclusion without further subdivision. The bound uses the fixed-$x$ radial time at the relevant width endpoint and the full angular period and initial phase ranges. On the small-width side the event exceeds $n+j_\sigma+1/2$ and on the large-width side it is below $n+j_\sigma-1/2$. The ledger checks 31,126 exterior boxes altogether.

At each split in $Z$ the ordered width intervals are compared with the two certified rectangle edges, zero and the outer band limit $0.01$. Every possible positive separation of serialized endpoints is charged by its full width times 24 times a common upper bound for the fold density on $2\kappa\le x\le1$, $0\le w\le0.01$. This density bound uses 128 logarithmic boxes in $x$. The additional charge is below $2.4\times10^{-49}$ sr in every case. The full outer cover starts at an $x$ where $\Theta_i(x,0)<\kappa^{2/3}24^2$ and $\partial_w\Theta_i(x,w)<0$ over the entire band. The near branch is monotone in $x$ and invisible at $2\kappa$. The outer radial grid extends to $x=3$. For each of 128 logarithmic panels we recheck invisibility or inflate the archived necessary width by a factor 1.01, verify the clock bound $\Lambda/T<n-1$ above it, and recompute the full remaining geometric area using [the positive bounds](../stage11/tail_budgets.py). This uses no cap occupation model.

On $0\le Z\le10$ the [new atlas](grid.py) inherits the [holomorphic and physical branch proof](../stage48/preclassifier_audit.md) and the [injectivity argument](../stage48/interval_cap.md). The Stage 11 root estimates are padded by $0.08$ in log width when forming the canonical rectangles. Where saved root intervals become broad, intersect their hull with the rectangle after removing $0.079$ from each pad. This retains a $0.001$ log-width collar beyond the root bounds. The projection to the sheared turn coordinate encloses all required widths. The sign-changing root brackets are disjoint. Real Carlson integrals use complex ball functions on their checked real domains. Floating proposals never decide any cap membership. The Bernstein parameter is 4 and the interpolation errors include all coefficient rounding. For $n=20$ the polynomial degree is 12 in each variable, the integer scale is $S=2^{40}$ and the density multiplier is $10^8$. For $n=93$ they are 17, $2^{35}$ and $10^{12}$. The terminal angular table has 384 intervals in $[1/4,3/4]$.

## Periodic area clipping

The [integer classifier](classify.cpp) keeps the dyadic Clenshaw, interpolation, derivative, Taylor, terminal and longitude reduction bounds of Stage 48. At $n=93$ many cells can meet more than one longitude image. Charging their entire upper mass would obscure the result. Instead integrate all images of the linearized phase at once. Write $L=2\lfloor S\pi\rfloor$ in integer units. At radius $0\le R<L/2$ the active set is a union of bands $[jL-R,jL+R]$. For $x+R=rL+v$ with $r\in\mathbb Z$ and $0\le v<L$, define

$$
H_1(x)=2Rr+\min(v,2R),\qquad
H_2(x)=2Rr(rL+L-2R+2v)+v^2-(v-2R)_+^2.
$$

These primitives are continuous at the joins. Almost everywhere $H_1'$ equals the indicator and $H_2'=2H_1$. With nearest-image center distance $d$ and affine half-spans $a,b>0$, symmetry and two integrations give the occupied fraction

$$
\frac{H_2(d+a+b)-H_2(d+a-b)-H_2(d-a+b)+H_2(d-a-b)}{8ab}.
$$

For a single nonzero span use the difference of $H_1$ at its two endpoints divided by the full span. Two zero spans give a point test. A negative radius gives zero and $2R\ge L$ gives one. The distance to the true period differs from the integer-period distance by at most twice the maximum nearest-image index in integer units. For center phase modulus $P$, the index is bounded by $\lfloor P/L\rfloor+1+\lfloor(a+b)/L\rfloor+2$. This accounts for all wraps of the affine approximation. The other errors shift the argument of a distance function with Lipschitz constant one. Shrink the lower band and expand the upper band by their total. No derivative of an interpolation remainder is used.

The area fraction is rounded down or up on a $2^{24}$ grid by exact integer division. The larger half-span is checked below $2^{48}$ before nontrivial division. The numerator is bounded by $8ab$, so the scaled numerator fits signed 128-bit arithmetic. The bounds on coefficient norms, slopes, Hessians and density are retained and signed overflow traps enabled. The [regression test](periodic_test.py) independently sums exact rational image areas with both scales, including degenerate slopes and many wraps. All 816 cases passed with the undefined behavior sanitizer.

## Combining cap and sky areas

The same atlas also encloses the denominator by clipping the event polynomial to $0\le t\le1$, without a latitude restriction. At depth 12 any remaining partial leaf uses the same affine fraction with radius $S/2$ and an artificial period $32S$ only after proving that a second image is impossible. Otherwise its upper area is charged in full. Bin endpoints have zero geometric measure. Each leaf multiplies the occupancy bounds by the nonnegative density bounds and the dyadic area. The cap traversal uses depth 16. Across 640 signed strips there are 3815 patches, 11,203,929 cap leaves and 6,337,134 leaves that meet the multiple-image safety threshold.

For $Z>10$ the upper sum includes every canonical strip whose right edge exceeds 10, including straddlers in full. The sky lower sum includes only whole strips beyond the cut. The cap lower sum takes no credit there. Intersect the two geometric sky estimates on the main chart. Add the outer and serialization charges to the two upper areas, then divide each lower area by the opposite upper bound and conversely. No independence of the density and phase is assumed.

## Reproduction

From the project root, install the [pinned Python packages](../../reproducibility/requirements.txt) and use a C++17 compiler with signed 128-bit integers and overflow traps. The fast checks below reassemble the archived positive sums, verify the coverage records, re-evaluate the outer charges and test the periodic integrator. They do not rebuild the interpolation tables.

~~~sh
python3.12 -B research/stage51/assemble.py --check --cases 16 18 51 53
python3.12 -B research/stage51/periodic_test.py
python3.12 -B research/stage51/compare.py
~~~

A full calculation uses fresh work and output directories. The atlas stores a separate compressed file per signed strip. All temporary cell records are kept under the work directory. Only the four compact ledgers, exterior enclosures, certificates and ratios are required for subsequent assembly checks. Each ledger entry records a hash of the corresponding uncompressed atlas. Partition choices can vary with the numerical proposals across platforms.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage51/exterior.py --cases 16 18 51 53 --output tmp/cap51-results
python3.12 -B research/stage51/grid.py tmp/cap51 --cases 16 18 51 53 --workers 3
python3.12 -B research/stage51/assemble.py --work tmp/cap51 --cases 16 18 51 53 --output tmp/cap51-results
python3.12 -B research/stage51/assemble.py --check --cases 16 18 51 53 --output tmp/cap51-results
python3.12 -B research/stage51/compare.py --output tmp/cap51-results
~~~

The next accuracy question is the conditional area fraction at fixed $s$. Narrower bounds require both improved interpolation of the strongly varying longitude and a finer treatment of the angular endpoint intervals. A higher spin at similar $s$ requires a different integer order, so further comparisons should explicitly control the small mismatch in $s$.
