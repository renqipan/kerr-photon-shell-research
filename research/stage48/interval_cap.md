# The critical cap with an integer interval classifier

## Scope and inputs

The benchmark is the order $n=20$ exterior return at $\kappa=10^{-3}$ and $i=i_*$, with a ZAMO at $30M$, a reference sphere at $10M$ and a spherical cap of angular radius $0.4$ centered at zero longitude on the equator. The event is conditioned on both signs. The [area certificate](results/certificate.json) and [per-patch ledger](results/patches.jsonl) use new direct classifications on $0\le Z\le11$.

The calculation covers 176 signed strips with 1112 analytic patches. A maximum of 18 bisections along each branch gave 4,180,639 terminal cells, including 1,916,429 requiring an affine area bound. None needed the fallback for multiple longitude images. The results, rounded outward, are

| Quantity | Lower | Upper |
| --- | ---: | ---: |
| Direct cap area through $Z=11$ in sr | $6.1466848864\times10^{-10}$ | $6.2598773361\times10^{-10}$ |
| Remaining main-strip charge in sr | $0$ | $4.3769749737\times10^{-12}$ |
| Outer charge in sr | $0$ | $2.9966995150\times10^{-16}$ |
| Full cap area in sr | $6.1466848864\times10^{-10}$ | $6.3036500825\times10^{-10}$ |
| Order-$20$ area in sr | $1.5948455858\times10^{-8}$ | $1.6095650373\times10^{-8}$ |
| Conditional cap fraction | $0.03818848411$ | $0.03952514362$ |

For the certified fraction endpoints $L,U$, the relative half-width $(U-L)/(U+L)$ is below $1.720\%$. The [independent ray estimate](../stage44/results/cap_certificate.json) $0.03851554339$ is inside. The direct area interval contributes about $72\%$ of the numerator width and the main-strip tail contributes about $28\%$. These percentages are a guide for refinement. The half-width is a deterministic enclosure size, with no probabilistic interpretation.

The upstream hypotheses are the [Stage 11 exact-order geometric enclosures](../stage11/results/validation.json), including their width brackets, the strict exclusions, and the outer geometric cover. The replay checks their recorded inequalities, coverage and sums with [the coverage routines](../../reproducibility/check_coverage.py). It does not regenerate the original interval root and derivative searches. No previous direct cap classification, azimuthal averaging estimate, empirical phase pad or sampled cap fraction enters the bounds. The argument replaces the floating classifier. It does not retroactively certify the binary64 operations in Stage 44.

## Analytic inputs to the classifier

The [atlas generator](atlas.py) reuses the [Stage 44 fold and complex estimates](../stage44/cap_atlas.py). The [analytic audit](preclassifier_audit.md) derives the three fields, verifies the branch choices and details the complex continuation. Let $p=r_t-r_c$ and $v_p=\log p$. The canonical width rectangles on each label strip project into a common sheared interval in $v_p$. The strip endpoints are dyadic. The shear can be any finite dyadic number because the corresponding shift is subtracted in the outward projection. The numerical proposal for the number of subdivisions only determines a partition. The map on each patch is

$$
Z=Z_c+d_z z,\qquad v_p=v_c+\lambda d_z z+d_v v,\qquad (z,v)\in[-1,1]^2.
$$

At fixed $p$, the rationalized small width root is identified by a positive discriminant derivative factor. The fold derivative along that root stays positive up to the canonical cover. The negative constant term of the displaced radial quartic and its negative linear and positive cubic coefficients give a unique positive root by Descartes' rule. Thus a ray meeting the order and cap conditions within the covering rectangles is physical, and the coordinates are injective apart from shared boundaries. Both signs use their own order offset. For details of the coordinate Jacobian and the holomorphic extension see the [Stage 44 formulas](../stage44/results_summary.md).

In particular the enlarged rectangles do not inflate the lower area. At the observer a sky direction fixes the null momentum up to a positive scale, hence fixes $(\ell,q)$ and the initial sign except on the fold. The physical anchor arc $[x_L,x_R]$ is connected by concavity of $3-x-4\kappa^2/x^2$. On this whole arc $\ell_x=-2h/a-3wx/(4a\sqrt{1+x})<0$. For any fixed $\ell$ the widths satisfying $\ell(x_R,w)\le\ell\le\ell(x_L,w)$ form an interval since both endpoint functions are affine. Along this level set $q$ increases strictly with $w$ because $(\partial_w q)_\ell=-B_o/\ell_x>0$ with the positive impact Jacobian $B_o$. This proves uniqueness of $(x,w)$ before any visibility cuts. The positive outer root fixes $p$ and $\Theta_i$ fixes $Z\ge0$, so no two patch interiors can count the same ray. On every enlarged rectangle the physical checks give $q_c>0$, $0<w<0.01$ and $1+\kappa<r_t<10$. A point counted toward a lower bound has $1/4\le t\le3/4$ in the actual order-$20$ bin. It therefore belongs to the target set independently of how tightly the inherited width rectangles enclose that set. Outside the direct range only upper charges are added.

On each real patch, enclose three functions, the phase $t$ measured from the start of the exact bin, the longitude up to the terminal angular primitive, and the positive sky density scaled by $10^8$. The degree in either variable is at most $14$. With $N=15$ and Bernstein parameter $r=4$, the discarded Chebyshev coefficients have total absolute mass bounded by $8M r^{-N}/(1-r^{-1})^2$, since each tensor coefficient is bounded by $4M r^{-i-j}$. Interpolation at first-kind roots aliases each single mode to a mode bounded by one, including the zero mode or an identically zero interpolant. The error from both the original and aliased tails is bounded by twice that mass. If $c_{ij}$ is an Arb coefficient enclosure, replace it by an integer $C_{ij}$ on the grid $S=2^{42}$. The stored integer error is rounded upward from

$$
S\left(\frac{16M r^{-N}}{(1-r^{-1})^2}+
\sum_{ij}\sup\left|c_{ij}-C_{ij}/S\right|\right).
$$

For the terminal table write $\chi=\operatorname{am}((2t-1)K(m),m)$ and $u_+=\cos^2\theta_-$. The proposal for $\chi$ must have modulus below one radian. For $m<0$, multiplying the Arb residual in the incomplete first integral by $[1,\sqrt{1-m}]$ encloses the inverse correction by the mean value theorem. The longitude primitive is increasing since $\ell>0$, and the allowed longitude half-width

$$
\beta(t)=\arccos\left(\frac{\cos(0.4)}{\sqrt{1-u_+\sin^2\chi}}\right)
$$

is greatest at $t=1/2$ and decreases toward either end. When the latitude excludes all longitudes the table uses an explicit negative sentinel for the upper bound. When support is inconclusive it assigns zero to the lower bound and an outward upper bound, falling back to $0.4$ if necessary. The enclosure excludes both quarter points, also checked using $u_+/(1+\sqrt{1-m})>\sin^2(0.4)$. By symmetry and monotonicity the cap vanishes outside $[1/4,3/4]$ within the unit bin. The table uses 1536 equal subintervals there. The positive half is computed by Arb and the other half by symmetry.

## Integer decision and integration proof

The [classifier](classify.cpp) uses signed integers. Throughout this section errors are in integer units $1/S$. A cell has dyadic half-widths $2^{-i},2^{-j}$ and exactly representable center since $i+j\le22$. At an evaluation point a Clenshaw multiplication is truncated toward zero only after a signed 128-bit product. Its local error has modulus below one unit. Each additive error in a recurrence step contributes to the returned value with a multiplier $T_k$ of modulus at most one. The first pass incurs at most $N$ units per row. The second combines $N$ such errors and incurs its own $N$ units. The absolute bound is therefore $E=N^2+N=240$, also for the separately formed integer polynomials of the two first derivatives.

For the represented polynomial the sums of $|C_{kl}|$ times $k^2$ and $l^2$ enclose both first derivative magnitudes. The corresponding multipliers for the Hessian are $k^2(k^2-1)/3$, $k^2l^2$ and $l^2(l^2-1)/3$. These follow from the endpoint maxima of Chebyshev derivatives. The polynomial value at the cell center, expanded by $E$, the stored error, and each slope times its half-width rounded upward, covers every point. No derivative of the interpolation residual is taken.

Intersect the phase interval with $[1/4,3/4]$. An empty intersection gives zero. Otherwise floor the left and ceil the right lookup indices by integer division, with the table endpoints included. Use the left lower and right upper primitive, the smaller lower rim, and the larger upper rim, inserting the equatorial upper bound whenever the index range contains the midpoint. A lower area is credited only if the original phase interval lies wholly in $[1/4,3/4]$. This prevents phase leakage from an adjacent order.

For the absolute integer center longitude $P$ after adding the integer midpoint of the terminal interval, set $L=2\lfloor S\pi\rfloor$. Compute $d=\min(P\bmod L,L-P\bmod L)$. The nearest multiple index for both periods is at most $\lfloor P/L\rfloor+1$, so the distance error is at most $2(\lfloor P/L\rfloor+1)$. Include this amount and the larger distance from the integer midpoint to the terminal endpoints. If the upper distance is below the lower rim the entire eligible cell is inside. If the lower distance exceeds the upper rim it is outside. Otherwise subdivide or use the following final bound.

For the affine part of the represented longitude polynomial let $a,b$ be the floor of the absolute calculated derivatives times their respective cell half-widths. In addition to the center and terminal errors, include $(E2^{-i}+E2^{-j})$ rounded upward term by term, two units for the floors, and

$$
\tfrac12 H_{zz}2^{-2i}+H_{zv}2^{-i-j}+\tfrac12 H_{vv}2^{-2j}
$$

rounded upward term by term. Call the resulting total error $e$. If $a+b+e+\beta_{\max}\ge\lfloor S\pi\rfloor$, retain the entire positive upper area and zero lower. Otherwise only the selected longitude image can contribute. Shrink the lower rim and expand the upper rim by $e$. A nonpositive shrunken radius receives zero lower mass.

The affine area fraction at radius $R$ is the difference of two CDFs at $a+b-d\pm R$ for a sum of independent uniforms on $[0,A]$ and $[0,B]$, with $A=2\min(a,b)$ and $B=2\max(a,b)$. For $0<A\le B$ the interior branches are

$$
F(x)=
\begin{cases}
x^2/(2AB), & 0<x<A,\\
(2x-A)/(2B), & A\le x\le B,\\
1-(A+B-x)^2/(2AB), & B<x<A+B .
\end{cases}
$$

For $A=0<B$ use the uniform CDF, and for $A=B=0$ use a direct distance test. Compute $\lfloor QF\rfloor$ exactly with $Q=2^{24}$. Subtracting or adding one count bounds the difference of the two floored CDFs. Intersect the resulting fraction range with $[0,1]$. Multiplying the two bounds by the corresponding nonnegative density bounds is valid for any correlation between phase and density.

At maximum depth $D$ each leaf at depth $d$ contributes its density integer times its occupancy integer times $2^{D-d}$. The patch scale for this sum is $4d_zd_v/(10^8SQ2^D)$, evaluated outward by Arb. The complete binary partition is checked by the node and leaf counts. The program enforces coefficient norm, slope and Hessian bounds below $2^{55}$. The derivative coefficient norms are at most the corresponding slope sums. Each internal Clenshaw coefficient has magnitude at most $N$ times the coefficient norm plus the summed local truncation contributions, by $|U_k|\le k+1$. The products fit signed 128 bits. The CDF numerator after scaling is below $2^{115}$ since $B<8S$. Total integer patch mass is below $512SQ2^D$ by the checked density bound. Compilation enables signed overflow traps and keeps all assertions active.

## Full area and replay

Every Stage 11 canonical strip whose right endpoint exceeds $11$ is charged at its entire geometric upper area, including a strip crossing the cut. Add all outer-box geometric upper bounds. Assign zero lower cap weight to both tails. Sum the original geometric strip lower bounds for the denominator lower limit. Sum their upper bounds plus the full outer charge for its upper limit. Divide the lower cap area by the upper denominator and the upper cap area by the lower denominator. These operations use Arb throughout.

Run from the project root with the [pinned Python packages](../../reproducibility/requirements.txt) and a C++17 compiler supporting signed 128-bit integers and overflow traps. Use a fresh working directory for the generated interpolation tables.

~~~sh
python3.12 -B research/stage48/atlas.py tmp/cap48 --stop 88 --workers 3
python3.12 -B research/stage48/certificate.py tmp/cap48 --output tmp/cap48/results
python3.12 -B research/stage48/test_classifier.py
~~~

An independent build at a different optimization level with the undefined behavior sanitizer enabled produced identical per-patch results on all 176 signed strips using the same atlas. The following commands repeat the check.

~~~sh
python3.12 -B research/stage48/certificate.py tmp/cap48 --sanitize --output tmp/cap48/sanitized
cmp tmp/cap48/results/patches.jsonl tmp/cap48/sanitized/patches.jsonl
~~~

The command below checks the archived integer-area sums, geometric coverage and final endpoints without rebuilding the atlas. To repeat the interpolation and clipping proof use the full commands above. The ledger records hashes over the canonical JSON contents of each atlas strip, independent of the gzip headers. Floating proposals can change the partition or the last few digits of an interval bound across platforms. Admissibility checks apply to every such proposal.

~~~sh
python3.12 -B research/stage48/certificate.py --check-ledger
~~~

The [rational tests](test_classifier.py) check 313 synthetic areas with exact inclusion-exclusion values, including zero slopes, period shifts, ineligible latitude and three subdivision depths. Their agreement is a regression check. The interval argument above supplies the error guarantee.
