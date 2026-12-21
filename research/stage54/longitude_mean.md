# A numerical control for the longitude of the cap

The [interval comparison](fixed_s_cap.md) fixes the cap center at zero longitude. A complementary quantity is the mean conditional fraction $\bar f$ over a uniform rotation of that center along the equator. The denominator is independent of this rotation. For emission latitude coordinate $z=\cos\theta_s$ the fraction of longitudes that include a ray is

$$
A(z)=
\begin{cases}
\pi^{-1}\arccos\!\left(\cos(0.4)/\sqrt{1-z^2}\right),& |z|<\sin(0.4),\\
0,&\text{otherwise}.
\end{cases}
$$

This follows by solving $\sqrt{1-z^2}\cos(\phi_s-\phi_c)\ge\cos(0.4)$ for $\phi_c$. Integration over the sky with weight $A(z)$ eliminates the rapid longitude oscillations and preserves the inclination dependence of the latitude and the geometric weights. The following values are **numerical estimates** for this different observable.

| $\nu$ | $n=20$, $s=2$ | $n=93$, $s=2$ | $n=93$, $\kappa=10^{-5}$ |
| ---: | ---: | ---: | ---: |
| $-16$ | 0.03131541 | 0.03873509 | — |
| $-8$ | 0.03463590 | 0.03895751 | — |
| $-0.5$ | 0.03850587 | 0.03916411 | 0.03916405 |
| $0$ | 0.03872100 | 0.03917454 | 0.03917450 |
| $+0.5$ | 0.03888612 | 0.03918274 | 0.03918271 |

In the first two columns $\kappa=(2/n)^3$ and $i=i_*+\nu\kappa^{2/3}$. The last column uses the [Stage 51 spin](../stage51/cap_grid.md), giving $s\simeq2.00362426$, and updates the inclination with that spin at the same $\nu$. The difference $\bar f(+0.5)-\bar f(-0.5)$ falls from about $3.80247\times10^{-4}$ to $1.86294\times10^{-5}$ at exact scaled order. Changing to the earlier spin at $n=93$ changes each of the three means by less than $6.42\times10^{-8}$ in this calculation. This check gives no such guarantee for a fixed longitude. At $n=20$ and $\nu=-16$ the longitude mean is about $3.13\%$ while the fixed-center fraction is certified below $2.43\%$.

## Numerical checks and limitations

The [calculation](longitude_mean.py) adapts the [Stage 34 solver](../stage34/reference.py). At fixed normal width $w$ and $b=\kappa^{1/3}$ it inverts $\Theta_i(x,w)=b^2 Z^2$ by ten Newton steps and uses the Jacobian $2b^2Z/\partial_x\Theta_i$. For each sign it bisects in $\log w$ between $-160$ and $\log(0.01)$ for both order endpoints and both grazing latitudes. The largest absolute residual of these four equations after 49 steps was below $7.16\times10^{-12}$. The code checks endpoint ordering, bin membership and visibility on the selected quadrature nodes. It assumes a single interval for each pair of roots.

Gauss integration uses panels in $Z$ with boundaries $0,2,5,9,14,19,24$. The selected integral uses $w=w_{\rm mid}+\Delta w\sin(\pi v/2)$ with $-1<v<1$ and $\Delta w$ the half-width between grazing contacts. This removes the square-root factors at both ends. The unselected sky integral spans the entire bin. The coarse and fine node counts per panel for $Z$, width and radial integration are $(12,14,64)$ and $(22,26,104)$. Across 13 scenes the largest absolute change in the mean was below $2.32\times10^{-12}$ and the largest relative change in total area below $4.63\times10^{-11}$. Adding panels $[24,28]$ and $[28,32]$ with $(12,14,104)$ nodes changed the mean by up to $3.20\times10^{-7}$ and added at most $5.747\times10^{-5}$ of the original sky area. The table includes both extra panels. All five $n=20$ total areas fall inside the corresponding sky enclosures.

These refinement differences do not bound omissions beyond $Z=32$, additional root branches or errors common to both resolutions. The [archived output](results/longitude_mean.json) retains the two resolutions, the added panels and the extended area-weighted means. To reproduce it from the repository root, run

~~~sh
python3.12 -B research/stage54/longitude_mean.py --output /tmp/kerr-longitude-mean.json
~~~
