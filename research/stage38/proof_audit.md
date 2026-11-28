# Dependency reconstruction and WP8 proof audit

The audit concerns the exact integer-order screen solid angle and finite-source selection on the physical band $q_c\ge0$, $0<w\le0.01$, at $R_s=10$, $R_o=30$. Set $b=\kappa^{1/3}$, $s=nb\in[1,6]$ and $i=i_*+b^2\nu$, $|\nu|\le1$. Both launch signs and the full event phase are included. The effective finite-cap constants refer to the fixed equatorial cap of angular radius $0.4$. Each numerical benchmark, asymptotic statement, and geometric or source functional retains its original domain.

## Core dependency graph

~~~mermaid
flowchart TD
    A[Exact separated potentials and normal impact band] --> B[Exterior turn and admissible endpoints]
    B --> D[Exact polar turn count and event graph]
    A --> C[Finite ZAMO solid angle and fold Jacobian]
    C --> E[Compact single-order density convergence]
    D --> E
    D --> F[Positive physical area and midpoint tails]
    C --> F
    E --> G[Model tail by Fatou and full-shell coefficient]
    F --> G
    E --> H[Compact azimuth averaging over a full order phase]
    A --> H
    F --> I[Full-shell bounded source limit]
    G --> I
    H --> I
~~~

The central geometric deduction is a coarea argument for the two edges of **one exact order**. Along the common label a width root contributes the factor $w/|E_v|$, where $v=\log w$ and $E=\Lambda/T+\varphi_\sigma$. Continuity and monotonicity of the model clock give its local inverse. The physical limits follow from a compact root theorem and independent control of the rest of the physical support. This route gives the required extra $b$ in a single-order measure relative to a cumulative band.

## A. Exact potential, branch, and counting

At the spherical anchor let $r_c=1+x$, $y=r-r_c$, $h=x+\kappa^2/x^2$, and $m=\sqrt{r_c}(2-x)/2$. Direct expansion in the normal width gives

$$
\begin{aligned}
\mathcal R(r)&=y^2(y^2+4r_c y+4r_c h)\\
&\quad-w\left(4r_c^{3/2}\Delta_c/x+2r_c^{3/2}(2+x)y+\sqrt{r_c}(4+x)y^2\right)
+w^2\bigl(m^2-\Delta(r)\bigr).
\end{aligned}
$$

The radial branch theorem must exclude a second exterior turn or a cut by either finite endpoint over the common band. The anchored potential and the Stage 4 and 6 full-band root bounds supply that input. The transformed quartic about the accessible simple turn has positive root-quotient coefficients, which avoid subtractive cancellation in the width derivative. On the compact scaling, with $Y=(r-1)/b^2$, $X=x/b^2$ and $\delta=w/b^4$, the leading radial polynomial is $4[(Y-X)^2(Y+X^{-2})-\delta Y]$. The outer scaled turn is $Y=X+p$ with $p>0$ satisfying $\delta=p^2(p+X+X^{-2})/(p+X)$. The right-hand side is strictly increasing. The exact band respects the physical boundary $q_c\ge0$. Away from its endpoints $\ell_x<0$, $q_w>0$ and $q_x\ell_w\ge0$, so the impact determinant is nonzero. At fixed $\ell$, increasing $w$ increases $q$ on the connected allowed width range. Thus impact label uniqueness and multiple event roots at a projected observer label are distinct questions. [Physical radial bounds](../stage4/全壳联合极限与时长界.md) · [Uniform root comparison](../stage6/全域显式常数与有限参数误差.md) · [80-digit-plus potential checks](results/structural_checks.json)

If the initial polar phase is $\varphi_\sigma$ in units of the actual half-period $T$, then

$$
n=\lfloor \Lambda/T+\varphi_\sigma+1/2\rfloor-\lfloor\varphi_\sigma+1/2\rfloor,\qquad
E=n+j_\sigma-1/2+t,\qquad 0\le t<1 ,
$$

where $j_\sigma=\lfloor\varphi_\sigma+1/2\rfloor$ away from the launch turning point. The convention excludes launch and includes arrival. The two signed launch phases approach one half from opposite sides. Their one-sided exact-order bins are adjacent at the turn and their finite-spin midpoint widths differ. At the exact fold the minus-side continuation can differ from literal launch counting on the single $Z=0$ slice. This slice has zero label measure for both area and the integrated midpoint trace. The proof needs the separate sign-wise extensions and root sum. It makes no pointwise identification of the two midpoints.

The Stage 19 finite complementary correction is necessary. Even $\Lambda=2-w$, $T=e^{-2w}$ illustrate that $\Lambda'<0$ can coexist with $(\Lambda/T)'>0$. The certified necessary-width slab uses $\Lambda(w_L)_{\rm lo}/T_{\rm full,hi}>21$ and $\Lambda(w_H)_{\rm hi}/T_{\rm full,lo}<19$ at order 20. $T_{\rm full}$ encloses the period on the entire allowed width band in that chart. A separate interval proof gives $E_v<0$ **inside** the enlarged slab. Thus endpoint exclusion, derivative sign, and branch continuation are three distinct inputs. The deliberately failed old narrow-slab diagnostic remains part of the record. [Stage 19 correction](../stage19/methods.md#2-completing-the-necessary-event-exclusion-argument) · [Structural floor and clock tests](results/structural_checks.json)

## B. Fold, compact inverse, and traces

The sky projection per sign is $d\Omega=S_o\,d\ell\,dq/\sqrt{\Theta_i}$. At fixed width use the exact observer label $Z=\sqrt{\Theta_i}/b$ and the monotonic near-sheet inverse in $x$, with $x_Z=2b^2Z/\Theta_x$. Cancellation gives the smooth fold formula

$$
\rho_{\kappa,\sigma}(Z,t)=
\frac{2b S_o B_o}{|\Theta_x|}\frac{w}{|E_v|},
\qquad B_o=\left|\frac{\partial(\ell,q)}{\partial(x,w)}\right|.
$$

The complementary polar amplitude is a smooth multiple of $bZ$ in this chart. Using the frame energy and the direction cosines directly gives the same sky factor, with $2S_o$ multiplying $d\ell\,d(p_\theta/E)$. Fixed $X$ and fixed physical $Z$ width derivatives differ by the $\partial_x$ drift term. The Stage 23 proof estimates that drift before using the clock sign and a separate slope comparison. It also interpolates the exact two-leg clock **on trial widths** independently of any unknown root. This avoids a circular use of recentered estimates available only at roots. [Stage 30 Jacobians](../stage30/normal_form.md#3-exact-screen-jacobian-and-the-four-powers) · [Independent derivation](blind_review.md)

At a finite core cut $Z_c(R)$ the two trial model levels $s\pm1/4$ bracket $E$ for every phase and sign, by the strict clock and visibility budgets. These produce physical trial rays inside the same connected inverse chart. Every physical zero in that near window obeys the global-then-local width tube and has strict negative $E_v$. Two downward transverse zeros of a continuous function on a connected interval would force a zero that is not downward transverse. This establishes uniqueness per sign **on the near sheet**, even when the derivative is bounded only at all possible zeros. Roots outside the near window and additional far-sheet roots at the same $Z$ belong to the separately charged positive complement. The existence claim needs the full trial bracket, while the derivative sign at zeros suffices for uniqueness. The midpoint sample is at $t=1/2$ on these explicit graphs. A geometric bound on the mass across all phases would not alone control the isolated trace. [Stage 23 root proof](../stage23/closure_proof.md#2-full-phase-existence-exactly-one-near-root-per-sign) · [Independent fold and midpoint diagnostics](results/structural_checks.json)

Keep the original $Z$ coordinate for the nonlinear functional. Define the linear operator $L\rho=(\rho(t)+\rho(1-t))/2-\rho(1/2)$, where all evaluations keep $Z$ fixed. For nonnegative residual density, $\|L\rho_{\rm res}\|_1\le G_{\rm res}+M_{\rm res}$. The reverse triangle inequality then bounds the change of the full $L^1$ functional. As a challenge, apply $Z'=Z+c(t-1/2)$ to the phase-independent density $\mathbf1_{1<Z<2}$ for $0<c<1$. Its original functional is zero, but in the displaced coordinate it is $c/2$. Root summation and common-label zero extension must precede the absolute value. A single fixed $Z$ cutoff creates no boundary atom; a moving cutoff or an uncounted sheet would need its own positive mass and trace charges. [Stage 23 complement](../stage23/closure_proof.md#3-boundary-trace-and-physical-complement) · [Finite multiple-root witness](../stage28/midpoint_branches.md)

## C. Limits, derivatives, and quantitative tails

On each fixed compact window the root-regularized radial integrals have positive denominators and an integrable $O((1+u^2)^{-1})$ envelope in the root variable. For the clock the long finite endpoint and sextic perturbations together cost $O(b)$ after scaling. The compact width derivatives used for the inverse admit integrable bounds from the same polynomial. The azimuth has an additional inverse-radius factor and tighter compact estimates. The fixed-core density therefore has the limit $b^{-6}\rho_{\kappa,\sigma}\to a_0=2S_*\,\delta_s/(-J_{0,v})$, uniformly in phase. The model clock is $J_0=b\Lambda/T$ in the leading variables. Its inverse width at $J_0=s$ determines $a_0$. [Radial normal form](../stage30/normal_form.md) · [Compact phase calculation](../stage24/source_limit.md#2-the-fast-azimuth-on-a-compact-order-core)

Stage 23 comparisons use **two** positive physical tail budgets, for integrated area and the isolated midpoint. The inner excluded region is invisible. On the intermediate region the local clock-slope factor supplies an extra $b$ for a single order, so an all-orders width band alone would be too large by a factor of order $b^{-1}$. Far labels have exponentially small eligible widths with a separate screen-area and trace bound. For the missing model mass, fix $r\ge64$ in the original Stage 23 tail argument, take integer sequences $n_jb_j\to s$ using ceilings or floors at the allowed endpoints, and apply Fatou to nonnegative rescaled densities. A model point strictly above the radial cutoff eventually lies above the physical cutoff under the finite label inverse. The single cutoff level has zero model label measure. The proof uses the same argument for the separately controlled midpoint trace. The later Stage 24 improved tail and affine core are a different certified domain; the old $r\ge64$ guard is retained when using the old constants. These arguments close the full-shell limit without interchanging the unbounded radial integration with an unjustified derivative. [Stage 21 tail bounds](../stage21/quantitative_progress.md) · [Stage 23 model-tail transfer](../stage23/closure_proof.md#4-the-same-model-coefficient-tail) · [Stage 24 affine windows](../stage24/threshold_proof.md)


The resulting limits, uniform on the declared family, are

$$
a_0(Z,s,\nu)=\frac{2S_*\delta_s}{-J_{0,v}},\qquad
C(s,\nu)=2\int_0^\infty a_0\,dZ>0,
$$

$$
b^{-6}G_\kappa\to C,\qquad b^{-6}M_\kappa\to C,\qquad
b^{-6}\mathcal E_\kappa\to0,\qquad
b^{-6}A_{\rm cap}\to p_{0.4}C.
$$

Here the coefficients are evaluated at the actual integer-scaled $s$ and the actual offset $\nu$. The two signs account for the factor in $C$. Positivity comes from the positive width root and the nonzero model clock slope on a nonempty visible interval. The uniform relative version uses the separate certified lower for $C$.

The identity $C=-\partial_s\Phi$ belongs to the **limiting model**. There the inverse-width derivative has an integrable exponential envelope, also for $s$ in a compact interval away from zero. The positive exact geometric single-order coarea supplies the physical limit. For comparison, $-2s+\epsilon\sin(s/\epsilon)$ decreases and converges uniformly but its derivative keeps an order-one oscillation. Formal differentiation of a physical cumulative estimate would therefore be insufficient even with monotonicity. [Model differentiation and tails](../stage31/crossover_theory.md#coefficient-cumulative-derivative-and-regular-quadrature)

## D. Source averaging, stationary points, and quantitative upgrades

Stage 24 uses the complete compact event bin. For the radial azimuth derivative the leading integrand decreases with $p$, as does the clock integrand. Their ratio gives a strictly positive lower for $b^2\Phi_t$ on each fixed compact region. The polar endpoint term can contribute at order $b^2$ to the normalized first derivative and at order $b$ to a normalized second width derivative. Those derivative orders must remain distinct. The observer amplitude is regular in $bZ$, including the fold, and the two launch parities differ only by a reflection for the equatorial cap. The bounded periodic primitive of the zero-mean indicator gives a compact averaging estimate uniform in entry azimuth. The cap edge has finite variation. The complementary source and model masses are dominated by their separate positive geometric tails, so first taking $b\to0$ on a fixed core and then growing the core is valid. This proves the qualitative cap fraction $p_{0.4}$ and the continuous-source extension in Stage 33. Its indicator extension requires zero limiting boundary mass. [Stage 24 source proof](../stage24/source_limit.md) · [Stage 33 weak-source theorem](../stage33/source_measure.md)

At the critical benchmark, Stage 15 gives opposite azimuth speeds at $x=1.9$ and $2.1$ on a joined midpoint branch outside the main domain. Its clock derivative remains negative. The intermediate-value argument uses the regular branch and overlap guards. At a sign-changing analytic zero, the midpoint term $\int A/|\Phi_t|$ diverges with positive density. The raw inverse-speed BV functional across this point cannot be bounded by area. The physical discrepancy between a bounded indicator and its azimuth average remains bounded by positive geometric area, or by a separate stationary-safe enclosure that avoids dividing by speed. This settles which quantities may be charged to the complement. It does not infer general phase-sign charts on all 103 finite cases. [Stage 15 stationary branch](../stage15/methods.md#a-genuine-source-phase-stationary-point-in-the-complement) · [Stationarity replay](results/stationary_replay.json)

The quantitative chain uses stronger inputs than the qualitative cap proof:

| Stage | New estimate and audit gate |
|---|---|
| 25 | Relative recentering of positive model slopes, full radial azimuth through one width derivative, and the cap bracket with a frozen positive phase frequency. The periodic primitive includes both endpoints. Absolute budgets and guard monomials are checked on their declared affine window. |
| 26 | The squared-latitude cap bracket integrates exactly against an integrable square-root edge estimate. The gain uses positivity of the occupation and the lower speed guard, not a pointwise smooth derivative of the cap edge. The sextic contribution to the clock derivative has an integrable improved bound. Exact and model source tails can be charged by the larger of their nonnegative bounds rather than their sum. |
| 27 | Positive moment comparison for the same turning-root variables. For $Q=A+Bu^2+4u^4$, $(u/\sqrt Q)'=(A-4u^4)/Q^{3/2}$. The boundary sign and the decreasing nonnegative weight transfer the quartic slope error to the constant moment. Recentered clock and azimuth errors enter the speed only after their denominators are guarded. |
| 28 | Later tightening uses a joint radial slope ratio plus separately budgeted density, tails, and finite direct strips. This is included as a scope cross-check of the current archive and cap interval. |

The finite source interval and the effective asymptotic source theorem are distinct deliverables. The replays below recheck selected constants and stored coverage assemblies. They do not recompute every historical expensive interval integral or certify arbitrary bounded measurable source weights. [Stage 25 source proof](../stage25/source_proof.md) · [Stage 26 integrated edge and clock](../stage26/phase_and_clock.md) · [Stage 27 positive moments](../stage27/shared_radial_slopes.md) · [Stage 28 tightening](../stage28/joint_ratio.md)
