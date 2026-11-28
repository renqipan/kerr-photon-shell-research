# Independent derivation record

The independent reviewer was started in a fresh context. The initial prompt supplied the Kerr potentials and impact-band map, finite endpoints, exact turn selection, scaled variables and critical inclination. It omitted the repository proof, formulas for the coefficient and proposed averaging steps. The reviewer did not inspect the repository proofs. The following is the reconciled record of findings after the blind derivation. This is an independent model derivation, with expert author review still open.

## Results independently recovered

With $P(Y)=(Y-X)^2(Y+X^{-2})-\delta Y$ and $Y_t>X$ its outer root, the limiting scaled two-leg radial lapse is $\mathscr T=\int_{Y_t}^\infty dY/\sqrt P$. The polar half-period at the limiting impacts is

$$
T_* =2\int_0^{\sqrt{2\sqrt3-3}}\frac{dz}{\sqrt{3-6z^2-z^4}} .
$$

When the upper root is used to parametrize width and the radial variable is shifted to that root, both denominator coefficients increase with the root. Thus $\mathscr T_\delta<0$ and $\mathscr T=sT_*$ has a unique width root. This yields a single-order scaled width $bT_*/|\mathscr T_\delta|$ on compact charts. These formulas agree with $J_0=\mathscr T/T_*$ and $\partial_t\delta=b/J_{0,\delta}$ after convention conversion.

The reviewer obtained the finite ZAMO measure directly from the photon direction in the local frame. In the signed canonical coordinates $\ell$ and $\beta=p_\theta/E$ its Jacobian is

$$
J_{\rm Z}=\frac{\Sigma\Delta}{\mathcal A\sin i(1-\omega\ell)^2\sqrt{\mathcal R_o}},
\qquad
d\Omega=J_{\rm Z}|d\ell\,d\beta|.
$$

The exact signed fold label $\beta/b$ absorbs the visibility singularity. The determinant in scaled width and this label is $b^5[1+O(b^2)]$ on compact sets. Equivalently each sign contributes

$$
\frac{J_{\rm Z,*}\,T_*\,g'(X)}
{2\sqrt{g(X)+c_i\nu}\,|\mathscr T_\delta|}\,dX
$$

to the limiting $b^{-6}$ area, on the visible portion. Here $J_{\rm Z,*}=2S_*$. Separate signed midpoint branches are required at the finite-spin fold, even though their leading widths agree.

The independent tail estimate identified the important intermediate-order shrinking factor. At large $X$ in the near region, the exterior turn width is exponentially small in $\sqrt X$. Combining the screen factor $x^{-1/2}$ with the width-to-phase factor of order $\sqrt x\,w$ gives an integrable tail of order $b^6\int_{M}^\infty X^2 e^{-c\sqrt X}\,dX$. Fixed exterior labels give exponentially small geometric area and require no global near-branch uniqueness claim. This recovers the area mechanism, while the independently required midpoint trace budget and certified constants are taken from the named historical proofs.

## Challenges retained

- A bound on complementary area cannot establish uniqueness, connectedness or smooth continuation of the two finite-spin midpoint branches. Their fold closures have different exact widths.
- Positivity of the leading azimuth speed on one compact chart does not extend through finite complementary stationary points.
- Averaging in residual phase at fixed label proves the required limit for continuous weights and for boundary-null indicators by approximation. It is insufficient for total-variation convergence over arbitrary bounded angular weights.
- The reviewer proposed a separate two-dimensional strategy for a stronger measurable-weight claim. It changes to exact terminal latitude away from turns and averages azimuth transversely on nonstationary model-label patches. It would need uniform exact patch, derivative and omitted-mass estimates before inclusion. The present audit keeps the established weak and boundary-null indicator results.
- The independent calculation provides support for the main algebra, scaling and local measure chain. It does not certify the archived interval integrations or substitute for independent expert scrutiny.
