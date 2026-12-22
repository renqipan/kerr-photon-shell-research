# Kerr photon ring checks

Python scripts for the two time cuts, northern hemisphere selection, numerical precision, error contributions and relative phase of the first two disk harmonics.

The archived inputs are available in the [reproduction archive](https://github.com/renqipan/kerr-photon-shell-research/tree/130b94d42f97f2318cb773bfda92bca8a5651119/reproducibility). The scripts here perform additional checks on those inputs. Run the following commands from the project root with the Python 3.12 environment in [requirements.txt](../../reproducibility/requirements.txt). To work from an extracted archive instead, unpack the accompanying ZIP into the archive root. It adds a single directory under `research`. Run without Python optimization so that assertions remain enabled.

~~~sh
python research/stage61/cutoffs.py
python research/stage61/hemisphere.py
python research/stage61/offsets.py
python research/stage61/charges.py
python research/stage61/shape.py
~~~

## Late fractions

For the unmasked sphere the scaled deficit at the onset is $\rho-u$. A bin of half-width $a$ has $u$ uniform on $[-a,a]$ at leading order. Integrating the square-root onset gives

$$
\Phi_a(v)=\frac{1}{a\sqrt\pi}\int_{-a}^{a}\sqrt{(v+u)_+}\,\mathrm{d}u
=\frac{2}{3a\sqrt\pi}\left[(v+a)_+^{3/2}-(v-a)_+^{3/2}\right].
$$

Polar turns use $a=1$ and completed equator crossings use $a=1/2$. Each convention normalizes by its own area. Direct phase quadrature and the analytic expression in [cutoffs.py](cutoffs.py) agree to better than $10^{-47}$ in absolute value for each of the four profiles at $v=0,B_R$. Using the limiting polar integral gives $T_*=1.214325323943791$ and $B_R=0.9340943830089357$. The crossing-to-turn ratio is $0.7071067811865475$ at $I_e$ and $1.064306329698995$ at $8$. These checks concern the limiting coefficients. The physical finite-order CDF bounds use polar turns.

## Selection by the northern hemisphere

For the polar-turn bin the terminal phase is exactly $n+1/2+u$. North corresponds to $(-1)^n\cos(\pi u)>0$. With $s$ and $\tau_{\rm edge}$ fixed and positive, the conditional density of $u$ at $D_t\le I_e$ tends to $3\sqrt{u}/2$ on $(0,1)$. The full order has limiting northern share $1/2$. Dividing the northern probability at this cut by the unmasked probability therefore gives $1/\sqrt2$ and $2-1/\sqrt2$ in the even and odd limits. At the other cut, $D_t\le 8$, the negative-screen share tends to $[B_R/(1+B_R)]^{3/2}=0.33563686\ldots$.

[hemisphere.py](hemisphere.py) clips the late phase interval at fixed label against the northern half-bin and integrates the exponential in phase analytically. It uses the archived spherical logarithmic-width approximation at $s=2,\ \tau_{\rm edge}=0.45$. The ratios are $0.72443$ at $n=40960$ and $1.27525$ at $40961$. Raising the Gauss order in $\sqrt{z_e/A}$ from 16 to 32, the $z_e$ cutoff from 36 to 64, and the radial and derivative orders changes both ratios by less than $10^{-12}$. This numerical comparison leaves the masked finite-order error open.

## Numerical resolution of a positive offset

The twelve archived rays use binary64 values of $\log w$ in a scaled radial polynomial. In [offsets.py](offsets.py), the smooth impacts and polar outputs at those widths equal their spherical values at both 40 and 65 decimal digits. Raising precision for the angular calculation alone resolves a negative period difference. The independent derivative at zero uses the positive-parameter elliptic integral and agrees with $[T(w)-T(0)]/w$ to relative error below $10^{-38}$ for the three precision settings below.

| $n$ | Digits | Largest $\log_{10}w$ | Largest $\log_{10}\lvert T(w)-T(0)\rvert$ |
| ---: | ---: | ---: | ---: |
| 640 | 125 | $-77.57$ | $-78.06$ |
| 2560 | 241 | $-193.30$ | $-193.78$ |
| 40960 | 1262 | $-1214.36$ | $-1214.85$ |

Each maximum is over four rays. The two original 105-digit integrations at $n=640$ also resolve the angular difference. None of these angular checks increases the accuracy of the input logarithms.

## Error contributions

[charges.py](charges.py) recombines the two drifts, core lower bound and two tail charges in all 302 rows of `research/stage57/results/bands.json.gz`. It checks coverage and compares each result with the stored CDF bound. With the three rounded ceilings used in (H16), the combined bound is $7.76722000000167\times10^{-13}$ before outward rounding to $7.7673\times10^{-13}$. This is one component of the full CDF error.

For the rotated cap, the script sums the 256 exterior charges per offset and verifies the underlying ledger hashes. If both signs on the inner sheet through $Z=24$ are included, the omitted area changes the mean by less than $0.003064$, $0.001409$ and $0.000076$ percentage points at $\nu=-16,-14,-8$, respectively. These figures exclude quadrature and missed interior intervals.

## Pulse shape after removal of the common time shift

[shape.py](shape.py) integrates the polar and radial moments on the inner annulus using Gauss orders 96 and 160, splitting at the limiting return blocker. Both quadratures agree within $10^{-11}$ with interval evaluation of $\Im(q_{12}/q_{02}-2q_{11}/q_{01})$ using `research/stage58/results/bounds.json`. The pairs of indices denote expansion degree and Fourier index. The real area normalization cancels. For the finite slopes the script uses the archived physical phase intervals, propagating opposite endpoints on the same continuous phase branch.

| Transmission | $\Im(L_2-2L_1)$ | Endpoint exponent of $\lvert\phi_2-2\phi_1\rvert$ |
| --- | ---: | ---: |
| $1$ | $-1.260653$ | $[0.31293,0.34070]$ |
| $1/2$ | $-1.010792$ | $[0.27059,0.30572]$ |

The orders are $2560,10240,40960$ at $s=2$ and $\tau_{\rm edge}=0.45$. The middle log-order has zero weight for this slope. Only the half-transmission interval excludes $1/3$. These enclosures do not bound the separate five-order sampling experiment.

At $n=40960$ the ratio of the half-transmission to full-transmission absolute relative phase lies in $[0.74346,0.75210]$. Each phase uses its own transmission limit. To check the quadratic coefficient separately, use the complex mean $\langle\cdot\rangle_m$ weighted by $p(y)\exp[imJ(R)/2]$. After subtracting the common term $m y_o$, the smooth contribution to $\Im K_m$ is

$$
\Im\left\{2\left[\langle y^2\rangle_m-\langle y\rangle_m^2\right]+\langle B\rangle_m\right\}+m\Re\langle y\rangle_m.
$$

The second moment here uses no complex conjugation. Add $\Im(q^{\rm b}_{2m}/q_{0m})$ from the moving boundary in (I3), then take mode 2 minus twice mode 1. Splitting the complex ball quadrature at the limiting blocker gives $0.673264$ for full transmission and $2.943467$ for half transmission. The moving boundary supplies zero in the first case and $2.432239$ in the second, or $82.63\%$ of the quadratic relative phase coefficient. This percentage concerns phase alone.
