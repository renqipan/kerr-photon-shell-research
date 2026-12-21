# A reversal in the inclination response

At $s=2$, $n=20$, $\kappa=10^{-3}$, keep the cap centered at zero longitude, radius $0.4$ rad and the geometry of [Stage 54](../stage54/fixed_s_cap.md). Write $f=G_{\rm cap}/G$, $i=i_*+0.01\nu$. The earlier five separated points suggested increasing occupation over a wide range of inclinations. We tested a sixth inclination inside the largest gap. **Global monotonicity on $[-16,0.5]$ fails in both directions.**

| Inclination offset | Enclosure of $100f$ |
| ---: | ---: |
| $-16$ | $[2.329896,2.426170]$ |
| $[-14-2^{-26},-14+2^{-26}]$ | $[3.693297,3.768729]$ |
| $-8$ | $[3.467261,3.510537]$ |
| $-0.5$ | $[3.845066,3.859683]$ |
| $0$ | $[3.866941,3.880085]$ |
| $+0.5$ | $[3.882594,3.896069]$ |

The [new enclosure](results/window/turnover.json) exceeds both its immediate neighbors by at least 0.18276 percentage points. The [continuity theorem](intervals.md) implies an interior maximum on $[-16,-8]$ and an interior minimum on $[-14,-0.5]$. Neither extremum has to occur at a sampled inclination. The new inclination was selected after the [earlier floating-point survey](../stage54/survey.py). The proof uses only outward enclosures. It leaves the sign on the **entire** smaller interval $[-0.5,0.5]$ open.

## Strict continuous subintervals

The [last-passage theorem](intervals.md) applies to the five brackets below. For each row the given $y$ fixes the left endpoint $u_y$ as the last solution of $\sigma f(v)-c(v-a)=y$ in the bracket. Each row proves the existence of a nonzero interval starting there with the indicated pointwise derivative bound on its interior and the same bound on all secants. The last column uses radians, and $f$ is a fraction.

| $[a,b]$ | $\sigma$ | $c$ | $y$ | $\sigma[f(b)-f(a)]$ exceeds | Derivative on a subinterval |
| --- | ---: | ---: | ---: | ---: | --- |
| $[-16,-14]$ | $+1$ | 0.005 | 0.025 | 0.0126712 | $\mathrm df/\mathrm di>0.50$ |
| $[-14,-8]$ | $-1$ | 0.00010 | $-0.036$ | 0.0018276 | $\mathrm df/\mathrm di<-0.010$ |
| $[-8,-0.5]$ | $+1$ | 0.00040 | 0.0353 | 0.0033452 | $\mathrm df/\mathrm di>0.040$ |
| $[-0.5,0]$ | $+1$ | 0.00014 | 0.038598 | 0.00007259 | $\mathrm df/\mathrm di>0.014$ |
| $[0,0.5]$ | $+1$ | 0.00005 | 0.0388009 | 0.00002510 | $\mathrm df/\mathrm di>0.005$ |

For example, even with the worst endpoint values on $[0,0.5]$, the tilted level 0.0388009 is strictly above $f(0)$ and strictly below $f(0.5)-0.000025$. The [verification](verify.py) uses unrounded enclosures for all five level tests. The [ledger](results/branches.json) also records the guaranteed width in **level** space. A lower bound on the angular length would require more information about the critical values or derivatives. These inequalities control branches within the brackets, without asserting monotonicity from one bracket endpoint to the other.

## Uniform enclosure of the new parameter window

The [proof driver](band.py) uses [Stage 54](../stage54/fixed_s_cap.md) with 1024 signed-support intervals per sign, the outer 256-panel cover, degree 12, density multiplier $10^{12}$, direct cut $Z=20$, cap depth 17 and sky depth 14. The numerical proposal uses the central offset. In every geometric equation, support witness, terminal lookup and outer area charge, the angle varies over the full stated real interval. Each support strip encloses the union of all required events. For every inclination the same enclosing atlas is integrated with a separate order and cap test. It is important to distinguish the moving physical domain from the common integration rectangles.

To avoid the interval dependency from interpolating hundreds of uncertain angular node values, enclose the three smooth fields at the center and bound their variation before classification. For each real pair of atlas coordinates use the complex disk $|\nu+14|\le D=2^{-5}$ in the [holomorphic estimates](../stage48/preclassifier_audit.md). In the common complex kernel the angle is now $i_*+0.01(-14+\Delta\nu)$, with both real and imaginary components of $\Delta\nu$ enclosed by $[-D,D]$. The simultaneous contraction, the two regularized radial integrals and the angular primitives use this larger argument throughout. The trigonometric functions are analytic on this small rectangle, the angle is separated from the poles of the cotangent, and the real physical fold is selected on the hull of the support and complex solution enclosures. The same complex field majorants $M$ now hold on the product of this disk and both Bernstein ellipses. Geometric patch corners, widths and shears are held fixed when varying the angle.

For $r=2^{-26}$, Cauchy's estimate bounds the change of a field by

$$
\sum_{k\ge1} M (r/D)^k=\frac{M}{2^{21}-1}.
$$

The code adds this amount, rounded upward in units of $2^{-40}$, to each center interpolation error. The terminal table is constructed directly on the real angle interval. The discontinuous order and cap decisions are enclosed only after the smooth-field error has been added. A direct interval evaluation of all node values in a preliminary narrower test gave a phase interval too wide for the integer guard. That discarded run is absent from the proof. The angular bound above is not a derivative bound for a mask.

## Replay

From the project root in the [pinned environment](../../reproducibility/requirements.txt), run the archived checks with assertions enabled. The second command additionally regenerates the support proof.

~~~sh
python3.12 -B research/stage56/verify.py --check
python3.12 -B research/stage56/band.py check --replay-support
~~~

For full regeneration use a fresh work directory, the inherited Stage 11 monotonicity inputs and a C++17 compiler with signed 128-bit integers and overflow traps. These commands regenerate the Stage 56 ledgers. As in Stage 54, floating proposals may differ between systems and are checked by interval inequalities.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage56/band.py support
python3.12 -B research/stage56/band.py atlas --work tmp/cap56 --workers 2
python3.12 -B research/stage56/band.py clip --work tmp/cap56
python3.12 -B research/stage56/band.py save --check-atlas --work tmp/cap56
python3.12 -B research/stage56/verify.py
~~~
