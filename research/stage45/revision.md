# Revision of the 30 November 2026 manuscript

The [revised paper](../../manuscript/kerr-photon-rings.pdf) retains the original title, authorship, finite observer, reference source sphere and selection of exterior returning rays. The area powers and the limiting joint distribution in Eq. (38) are unchanged. Section and equation references below use the revised numbering.

## Fixed-spin comparison

The original integration used 220 Gauss nodes in a sine-squared interpolation of $x$. For ordinary inclinations the part of the integration interval with $x=O(b^2)$ becomes too narrow for that rule as $b=\kappa^{1/3}$ decreases. The [revised predictor](../stage34/reproduce.py) interpolates $\log x$, evaluates the visibility factor by a divided difference from the nearer fold and splits the interval at detected crossings of the width ceiling. The ray areas used as denominators are unchanged.

| Case at $i=60^\circ$ | Original error | Revised error | Revised $G_{\rm fixed}$ in sr |
| --- | ---: | ---: | ---: |
| $\kappa=10^{-6}$, $n=200$ | $+9.41858\%$ | $+8.76968\%$ | $7.62598742\times10^{-16}$ |
| $\kappa=10^{-7}$, $n=431$ | $+16.41073\%$ | $+8.87955\%$ | $3.61658786\times10^{-18}$ |

Only the last row of Table II changes at the reported precision. There $G_{\rm ray}=3.32164116\times10^{-18}$ sr and the shifted cubic model still has a relative error of $-0.00281\%$. In the [36 cases](../stage34/results/geometry.json), the maximum relative change from 192 to 384 nodes per smooth interval was below $6.10\times10^{-13}$ for the fixed-spin model. The largest relative change under doubling the applicable cubic rules was below $8.71\times10^{-14}$. These diagnostics measure model integration sensitivity. The last column of Table II measures ray integration sensitivity. The saved run times refer to the original integration.

Figure 2 now shows the inclination profiles, their displaced maxima, and the convergence of finite-spin ray areas at both critical and ordinary inclinations. The [figure script](figures.py) uses the archived ray quadratures and the Stage 31 model.

## Interpretation and estimates

- **Sections II and V.** The count $n$ records polar turns on the two radial legs. A disk crossing at fixed $n$ has equator-crossing index $n$ or $n+1$ near the fold. The branch cosine in Eq. (49) belongs to this grouping. At a common equator-crossing index $k$, the leading shifts coincide for a common phase origin.
- **Section III and Appendix C.** Equation (30) compares the full area with $b^6C(s,\nu)$. Equation (C5) instead compares two spherical exponents at the same actual inclination. For $s=2$, $\tau_{\rm edge}=0.45$ and $n=2560$ the exponent differences are $0.24863446$ and $6.0752\times10^{-10}$, respectively. The full log area ratio in Table III is $0.10210$ because of the prefactors. The [diagnostic calculation](diagnostics.py) solves both visibility equations at 65 and 90 decimal digits for all three spins in Table IV.
- **Section VI and Appendix B.** The radial clock loses $1/T_*=0.82350255$ half-periods even with infinite endpoints. The finite endpoints contribute another $0.11059183$ to $B_R$. The derivation separates the quartic term of the radial potential from truncation of the two legs.
- **Appendix D.** Differentiating the angular lapse contributes the moving endpoint $A_j(\theta_s)\Lambda_v$. Its inclusion gives the normalized angular bound $O(x+\lambda_r xnw)$ and preserves the bin speeds in Eq. (41). The proof also treats the longitude derivative at fixed source latitude.

## Numerical scope

Table V gives the largest absolute change in a complex coefficient over $m=1,2$ and the two seeds when the central disk sample is increased from $2^{16}$ to $2^{18}$. For the transparent inner annulus the change reaches $0.0190$. The seed-7919 magnitude moves from $0.5466$ to $0.5283$ across the limiting value $0.5441$. Individual-ray phase accuracy does not bound this sampling error. The three archived independent cap quadratures give $3.87735\%$, $3.84660\%$ and $3.85155\%$. The separate interval $[3.746353\%,4.031630\%]$ uses a mixed-precision classifier whose binary64 rounding margins lack a complete proof.

The [version 1.2 replay](../../reproducibility/README.md) passed the 133-file manifest check, the Table II prediction replay and the archive audit after extraction. The moving-edge calculation was repeated for all three spins and all 96 parameter cells in Table IV. The cap classifier and full Sobol runs were checked through their saved outputs and resolution comparisons. Those large integrations were not regenerated. The paper cites the [version 1.2 snapshot](https://github.com/renqipan/kerr-photon-shell-research/tree/dd40fa81e3da2d6721462a9995e5c16a92fbae4b/reproducibility). The [version 1.1 archive](https://github.com/renqipan/kerr-photon-shell-research/tree/9533599df6006be1c4cb8b5e9f75586698636802/reproducibility) preserves the original inputs and predictions.

The submission sources were compiled with BibTeX and then independently from the unpacked archive using its supplied bibliography. Both builds matched the project build in extracted text on all 41 pages, with six figures, five tables and 41 references.
