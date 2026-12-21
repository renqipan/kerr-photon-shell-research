# Inclination dependence of the cap fraction at exact scaled order

The spin parameter and polar order are fixed throughout. We use $\kappa=1/1000$ and $n=20$, so $\kappa^{1/3}=1/10$ and $s=n\kappa^{1/3}=2$ exactly. Changing only the observer inclination $i=i_*+\nu/100$ gives a test of $f(\nu)=G_{\rm cap}(\nu)/G(\nu)$ at a single physical spin and integer order. The source sphere is at $10M$, the ZAMO is at $30M$, and the equatorial cap centered at zero longitude has angular radius $0.4$ rad. Both initial polar signs contribute. These are geometric solid angles, with no emissivity or frequency weighting.

## Enclosures and inference

**The normalized fraction is strictly ordered at all five tested inclinations.** In particular, $f(-1/2)<f(0)<f(+1/2)$ at this fixed spin and order. Moving from $-1/2$ to $+1/2$ increases the conditional fraction by between $0.5936\%$ and $1.3265\%$ relative to its initial value. This tests the normalized quantity directly. The much larger change in unconditioned cap solid angle would by itself give no such result.

The following endpoints are rounded outward. The last column bounds $(U-L)/(U+L)$ for each unrounded fraction enclosure $[L,U]$.

| Offset $\nu$ | $G_{\rm cap}$ in sr | Conditional fraction $f$ | Relative half-width |
| ---: | --- | --- | ---: |
| [$-16$](results/certificate_-16.json) | $[3.44918,3.58883]\times10^{-15}$ | $[0.02329896,0.02426170]$ | $<2.025\%$ |
| [$-8$](results/certificate_-8.json) | $[7.14087,7.22875]\times10^{-13}$ | $[0.03467261,0.03510537]$ | $<0.621\%$ |
| [$-1/2$](results/certificate_16.json) | $[4.50383,4.52075]\times10^{-10}$ | $[0.03845066,0.03859683]$ | $<0.190\%$ |
| [$0$](results/certificate_17.json) | $[6.19576,6.21652]\times10^{-10}$ | $[0.03866941,0.03880085]$ | $<0.170\%$ |
| [$+1/2$](results/certificate_18.json) | $[7.48436,7.51010]\times10^{-10}$ | $[0.03882594,0.03896069]$ | $<0.174\%$ |

The central relative half-widths previously reached $4.779\%$, $1.720\%$ and $5.513\%$ in [Stage 51](../stage51/cap_grid.md) and [Stage 48](../stage48/interval_cap.md). All ten pairwise differences in the [contrast ledger](results/contrasts.json) exclude zero. For the three central comparisons the smallest positive lower bound is above $2.51\times10^{-5}$. The relative half-widths describe deterministic enclosures.

| $(\nu_a,\nu_b)$ | $f(\nu_b)-f(\nu_a)$ | $f(\nu_b)/f(\nu_a)$ |
| --- | --- | --- |
| $(-1/2,0)$ | $[0.00007259,0.00035018]$ | $[1.00188086,1.00910724]$ |
| $(0,+1/2)$ | $[0.00002510,0.00029128]$ | $[1.00064692,1.00753233]$ |
| $(-1/2,+1/2)$ | $[0.00022912,0.00051003]$ | $[1.00593632,1.01326436]$ |

A separate [longitude-average calculation](longitude_mean.md) provides a numerical comparison. It does not enter the proof.

The two wider offsets were chosen after an exploratory [screen survey](survey.py). That survey solves crossing equations by floating-point bisection and samples an incomplete screen. Only the interval calculation enters the claims. The offsets $-16$ and $-8$ correspond to changes of $-0.16$ and $-0.08$ rad from $i_*$. They probe a wider range than the central triplet. The inequalities are pointwise finite-spin results. They do not establish monotonicity between points, a derivative at $i_*$, a trend with spin, or a different limiting occupation.

## Covering the order support

We use the [Stage 11](../stage11) fixed-$x$ radial monotonicity certificates for $\kappa=10^{-3}$, the physical tube $0<w\le 0.01$ and the same $x=r_c/M-1$ support as [Stage 48](../stage48/interval_cap.md). On the near branch $Z=\sqrt{\Theta_i}/\kappa^{1/3}$, with $0\le Z\le24$. The near branch has positive $\partial_x\Theta_i$ for $2\kappa\le x\le1$ and is invisible at its lower endpoint. For smaller physical $x$, $\Theta_i$ increases toward that endpoint as well, since $q_c\ge0$, $\ell>0$, $\ell_x<0$ and $q_x>0$. The upper geometric cover reaches $x=3$.

* At $\nu=-1/2,0,+1/2$ the calculation uses the archived 1024 Stage 11 event strips per sign. The [Stage 51 checks](../stage51/cap_grid.md) include the exterior exclusions, possible serialization gaps and the outer cover. The same recentering procedure closes all 618 formerly charged exterior boxes for the central case. Stage 11 derivative bounds enter as certified inputs.
* At $\nu=-16,-8$ the [new support calculation](cover.py) needs no event-root uniqueness in $w$. For every dyadic strip and each sign it constructs two positive dyadic widths $w_l<w_h$. The entire interval below $w_l$ has event phase strictly above the bin, and that above $w_h$ is strictly below it. For a fixed value of $x$ the radial time decreases with $w$. Consequently a bound at the relevant width endpoint, combined with the full $x$, angular period and initial phase ranges of a box, proves each strict exclusion. All children in a subdivision use a shared dyadic boundary. The interval inversion of the fold is repeated on $[w_l,w_h]$. The resulting rectangle only has to contain the order support. The integer classifier still checks membership in the order bin.
* For these two new offsets [the outer cover](tails.py) starts at a lower bound on $x(24,w)$ valid for every $w$ in the band. This follows from interval endpoint signs on the near branch. On each of 256 logarithmic panels it proves invisibility or certifies $\Lambda/T<n-1$ for all widths above a threshold. At the threshold the upper bound uses the positive reference integral or the [finite-endpoint mean-value estimate](../stage9/ball_kerr.py). The remaining area is bounded for both signs by the positive screen-density bound or the integrated fold bound of [Stage 11](../stage11/tail_budgets.py). The entire possible area is charged to the upper bounds of both observables.

For projection into $p=(r_t-r_c)/M>0$, the [atlas builder](refine.py) first verifies the negative constant and linear coefficients and positive quadratic and cubic coefficients of the displaced radial quartic. Its positive root is unique. At fixed $x,p$ the width derivative of the quartic is $-B_q+2Jw$, in the [turn-coordinate formulas](../stage44/cap_atlas.py). Since $0<x<1$,

$$
B_q\ge4(1+x)^{3/2}x(1-\kappa^2/x^2),\qquad J\le1+\kappa^2.
$$

The code proves the first lower bound exceeds $2(1+\kappa^2)w_h$ on each input rectangle. Hence $p$ increases with $w$ at fixed $x$, and the two endpoint root enclosures suffice. They use the full $x$ interval, allowing the actual $x$ to drift through the fold. The outward projection includes the shear in $\log p$. The [holomorphic continuation and Jacobian checks](../stage48/preclassifier_audit.md) and [injectivity argument](../stage48/interval_cap.md) continue to apply on the enlarged physical patches. The common real integration path in the complex majorant uses 24 panels per leg, with 48 panels for unresolved quotients. For the two wider offsets, a large finite phase majorant can also trigger 96 panels before classification.

## A sharper terminal decision

The three tensor interpolants represent the event coordinate $t$ in the unit bin, the longitude before the terminal angular primitive, and the scaled density. The two wider offsets use degree 12, with density multipliers $10^{13}$ at $-16$ and $10^{11}$ at $-8$. The three central offsets use degree 15 and multiplier $10^8$. For a faster evaluation at depth 24 or 25 we retain indices $0\le i,j\le7$ after interpolation. The sum of absolute discarded fixed-point coefficients is added to the uniform error, since $|T_i|\le1$ on each real patch. All use the Bernstein parameter 4, the integer scale $2^{40}$ and the periodic clipping fraction scale $2^{24}$.

A [new interval lookup](terminal.inc) exploits two curvatures. By reflection take $1/2\le t\le3/4$. Write $u=u_+$, $K=K(m)$, $\chi=\operatorname{am}((2t-1)K,m)$, $y=u\sin^2\chi$, with $m<0$. The positive longitude primitive $P$ has derivative proportional to $(1-y)^{-1}$, so $P$ is increasing and convex. The table verifies $u/(1+\sqrt{1-m})>\sin^2(0.4)$. While the cap is visible, $\sin^2\chi<1/2$ and

$$
y''=2u(2K)^2\left[(1-2\sin^2\chi)(1-m\sin^2\chi)-m\sin^2\chi\cos^2\chi\right]>0.
$$

For $\beta=\arccos(\cos(0.4)/\sqrt{1-y})$ the derivative

$$
\frac{d\beta}{dy}=-\frac{\cos(0.4)}{2(1-y)\sqrt{\sin^2(0.4)-y}}
$$

is negative and decreasing. Thus $\beta$ is decreasing and concave on its visible part. At a fractional table index $j+\lambda$, $0<\lambda<1$, the chord from $j$ to $j+1$ bounds $P$ above, and the extrapolated chord from $j-1$ to $j$ bounds $P$ below. For $\beta$ the inequalities reverse. The lower aperture uses a chord only if the right endpoint is certified visible with a positive lower bound. The upper extrapolation holds for every active ray since it was also active at both earlier points. A negative upper result therefore proves exclusion. The first interval uses monotonicity on the side missing a secant. All products use signed 128-bit intermediates and an outward unit after division. Reflecting restores odd longitude and even aperture. The lookup has 384 intervals at the wider offsets. For each central patch the [refined angular pass](angular.py) checks that the patch coordinates, density factors and complex majorants agree with the original degree-15 atlas. It then replaces the single lookup by four tables of 256 intervals, one per equal subinterval in the first patch coordinate $z$. This reduces the variation of the terminal source angles across a lookup. The new real fold enclosures are intersections with the original real enclosure, using the residual bound divided by a verified positive slope. The positive root $u$ solves

$$
a^2u^2+(q+\ell^2-a^2)u-q=0.
$$

At fixed spin $a$, its derivatives in $q$ and $\ell$ have the signs of $1-u$ and $-2\ell u$, respectively, because the quadratic derivative at the positive root is positive. Thus evaluating opposite corners of the $(q,\ell)$ box gives a second enclosure for $u$. Intersect it with the original interval and recompute $m$ and $K(m)$. The four initial subrectangles have first-coordinate centers $-3/4,-1/4,1/4,3/4$ and half-width $1/4$. Traversal starts at depth two in each, preserving both the total area and the depth convention.

The [classifier](clip.py) retains [periodic affine area clipping](../stage51/cap_grid.md) at cap depth 17 for the wider offsets, 24 at $-1/2$ and 25 at $0,+1/2$. At maximum depth 25 all dyadic centers are exactly represented at the chosen scale. The largest shift in Hessian ceiling division is 51, so even adding the rounding unit to a quantity below $2^{55}$ stays in signed 64-bit range. Products for integrated density remain in signed 128-bit range, with the scaled leaf contribution below $2^{25+49+24}$ from the density guard, area scale and clipping scale. The denominator uses depth 14. On a wholly occupied dyadic rectangle the linear part of the density polynomial about its center integrates to zero. For half-spans $a,b$ one can replace the slope error by

$$
\tfrac12 H_{zz}a^2+H_{zv}ab+\tfrac12 H_{vv}b^2
$$

when smaller. The classifier adds the evaluation and uniform interpolation errors in either case. Partial leaves retain the pointwise density bounds.

The direct cut is $Z=20$ for the two wider offsets and $Z=14.5$ for the central triplet. A strip straddling the cut is charged in full on the upper side. The lower cap sum takes no credit outside the direct range. Only the three central offsets use whole-strip sky lower bounds beyond the cut. Both charges outside the main chart and any serialization collar are included before interval division. Positive areas are divided using opposite endpoints. For $f_b-f_a$ the two endpoints are $L_b-U_a$ and $U_b-L_a$.

## Reproduction

Use the [pinned dependencies](../../reproducibility/requirements.txt), Python 3.12 and a C++17 compiler supporting signed 128-bit arithmetic and overflow traps. Run from the repository root with assertions enabled. The first command checks the compact ledgers, geometric records, outer bounds, positive sums and comparisons. The optional support replay rebuilds all new fold inversions and exclusion witnesses. Recreating numerical proposals bitwise can depend on the platform. The terminal test compares the integer bounds to closed forms at $m=0$, including uncertain visibility. A [second regression](polar_test.md) checks the negative elliptic parameter.

~~~sh
python3.12 -B research/stage54/report.py --check
python3.12 -B research/stage54/report.py --check --replay-support --cases -16 -8
python3.12 -B research/stage54/test_terminal.py
python3.12 -B research/stage54/test_polar_terminal.py
~~~

Full regeneration additionally reconstructs each complex atlas and reruns the integer decisions. The uncompressed atlas digest for each signed strip is in the corresponding area ledger. The fast checks alone do not repeat interpolation or the underlying Stage 11 monotonicity proof.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.12 -B research/stage54/cover.py -16 -8
python3.12 -B research/stage54/tails.py -16 -8
python3.12 -B research/stage54/center.py
python3.12 -B research/stage54/refine.py tmp/cap54 --cases -16 -8 --stop 160 --workers 4
python3.12 -B research/stage54/refine.py tmp/cap54 --cases 16 17 18 --stop 116 --workers 4
python3.12 -B research/stage54/angular.py tmp/cap54 --cases 16 17 18 --stop 116 --workers 4
python3.12 -B research/stage54/clip.py tmp/cap54 --cases -16 -8 --stop 160
python3.12 -B research/stage54/clip.py tmp/cap54/sharp --cases 16 17 18 --deep --stop 116
python3.12 -B research/stage54/report.py
~~~
