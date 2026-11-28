# Finite subcritical flash checks

The replay uses $s=2$, $\tau_{\rm edge}=b^2L^{3/2}=0.45$, and $n=160,640,2560$ from the Stage 37 scenes. It follows the circular ZAMO at $R_o=30M$. At each spherical fold label it solves the physical log-width bin using the exact clock and preserves the actual visibility potential as width varies. The calculation uses both observed polar signs, $0\le z_e=(x_0-x_e)/\ell_e\le18$, and the positive exact screen Jacobian. Latitude and longitude use the actual ray at its emission point. Three grids use 24, 48 and 80 label nodes, with 32, 96 and 128 width samples per predicted longitude turn and 96, 144 and 168 radial nodes. [Replay](replay_flash.py) · [Summary and phase samples](results/flash.json) · [Raw label contributions](results/label_quadrature.json.gz)

## Fixed flash and bounded transfer weight

The cap has center latitude $0.35$, longitude $0.6$, and angular radius $0.28$ radians. A second cap rotates the center longitude to $2.1$ without changing latitude. The fixed-source theorem gives an occupation of $2.23189\%$ for both caps. For the concrete circular emitter with $M\omega_s=0.06$, the cap has $1.97923\%$ of the predicted whole-sphere weight with the bolometric factor $\mathfrak g^4$. The source angles are defined in the stationary frame at the flash time. The table uses the finest grid and measures the time effect in the dimensionless centered deficit $D_t$. Each shift compares the corresponding capped and uncapped mean on the same grid.

| $n$ | Geometric cap fraction | Rotated cap | Bolometric cap fraction | Geometric mean $D_t$ shift | Bolometric mean $D_t$ shift |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 160 | 2.10201% | 2.14216% | 1.83334% | $-0.09262$ | $-0.10228$ |
| 640 | 2.18342% | 2.18468% | 1.92427% | $-0.02893$ | $-0.03224$ |
| 2560 | 2.21123% | 2.21011% | 1.95600% | $-0.00806$ | $-0.00966$ |

At $n=2560$ the mean geometric shift is small, but a statistic emphasizing a sharp time threshold can still respond to finite-spin changes. The maximum difference between cap and uncapped time CDFs is about 3.13 percentage points on the sampled thresholds. The finite compact-domain azimuth average gives a cap fraction of $2.21282\%$ in that scene. The agreement of averaged and original cap areas does not bound their difference for each threshold. In particular the coarse $n=160$ calculation gives a cap fraction of $2.01869\%$ and mean shift $-0.02217$, noticeably different from the finest grid. The cap boundary and sharp time threshold need higher resolution than the whole-shell area. The archived grid differences are diagnostics and do not yield finite-spin interval certification.

## Time spacing and loss of angular resolution

For each scene, the slope check uses three fixed radial labels $z_e=0.1,1,4$, both screen signs, and 33 exact event phases. Across these sampled labels, signs and phases, the maximum discrepancies of the finite secant speeds from $2T_*(1-2\Omega_o)/x_e$ are $7.91\%$, $3.37\%$ and $1.38\%$ as $n$ grows. An independent radial polynomial calculation using the Stage 34 screen solver checks the event phases and azimuth at the same impacts. The largest discrepancies across these checks are under $9.1\times10^{-13}$ in event phase and $4.7\times10^{-10}$ radians in unwrapped azimuth. The finest compact areas agree with the archived Stage 37 full-screen quadratures within $5.2\times10^{-8}$ relative on these cases. This comparison does not bound the finite omitted mass. [Stage 34 solver](../stage34/reference.py) · [Stage 37 comparator](../stage37/results/negative_overlap.json)

At $z_e=1$ on the positive screen sign, the solver finds five successive rays reaching the same source longitude modulo $2\pi$. Their source latitudes differ. For $n=160$, the four elapsed-time gaps are in $[12.8483,12.8801]M$. For $n=2560$ they are in $[12.6154,12.6156]M$, within $0.38\%$ of the receiver-corrected limiting spacing $12.56823M$. At $n=2560$ an equatorial source latitude slice of width $x_e$ scans $1.15023$ radians, compared with $1.15453$ predicted by the angular resolution law. The slices of widths $0.2x_e$ and $3x_e$ check the same scale. The finite-angle result directly tests where replacing longitude by a uniform angle can fail for a source restricted to a single label and a narrow latitude slice.

![Time spacing and angular resolution within one polar order](results/within_order_scales.png)

The comparison measures a sequence at fixed screen label and sign. A resolved intensity echo from a patch of shrinking extent on the whole screen also depends on radial phase variation, the patch's relative mass and the time response of the emitter. Those are separate from the unit-width-bin slope and fixed-mask weak law.

During the entry-point replay, the unqualified historical module name `reproduce` resolved to the Stage 31 script. The final entry point uses the qualified Stage 40 import for the spherical lapses and polar parameters. The full replay reproduced the SHA-256 hashes of the summary and compressed label archive.
