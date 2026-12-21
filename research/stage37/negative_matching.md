# Uniform matching below the critical Kerr inclination

Keep the finite ZAMO observer and source radii $R_o=30$ and $R_s=10$, the reference positive width band $0<w\le0.01$, and the exact half-open count of polar turns. Let $b=\kappa^{1/3}$, $s=nb\in[s_0,s_1]\Subset(0,\infty)$ and $i=i_*+b^2\nu$. Write $g(X)=8X-4/X^2$, $c_i=\Theta_*'(i_*)$, $L=g^{-1}(-c_i\nu)$, and $u=b^2L$. We take the joint limit

$$
L\to\infty,\qquad u\to0.
$$

Let $x_e=x_{\kappa,e}(i)$ be the inner root of the spherical visibility equation $\Theta_i(x,0)=0$. Let $\gamma_e=\gamma_\kappa(x_e)$ be the spherical radial instability per **polar half-period**, and $S_*$ the one-sign regular ZAMO sky factor at the critical limiting impacts. Then the geometric solid angle of the exact order on the whole physical shell is

$$
G_{\kappa,n}(i)
=512\,S_*\sqrt{2\pi T_*}\,
  \frac{x_e^{11/4}}{\sqrt n}\,e^{-n\gamma_e}\,[1+o(1)] .
\tag{1}
$$

The relative estimate is uniform in $s$ on the stated interval along these joint limits. In particular, if $\tau=b^2L^{3/2}$ and $C(s,\nu)$ is the critical coefficient of Stage 31, then

$$
\log\frac{G_{\kappa,n}(i)}{b^6 C(s,\nu)}
=\frac{sT_*(1+\sqrt3)}{12}\,\tau+o(1+\tau).
\tag{2}
$$

The unshifted critical coefficient therefore matches in the overlap $1\ll-\nu\ll\kappa^{-4/9}$. At $\tau\to\tau_0>0$ and $s\to s_*$ the ratio tends to $\exp[s_*T_*(1+\sqrt3)\tau_0/12]$. For $\tau\to\infty$ the same positive term is a leading logarithmic discrepancy; the exact-edge formula (1) still applies under $u\to0$. All statements concern the given physical scattering band and finite endpoints.

## The moving spherical edge

The exact impacts from Stage 30 give $x_e/u\to1$ and $h(x)/x=1+\kappa^2/x^3=1+o(1)$ for $x$ comparable with $x_e$. To establish the inner boundary uniformly over actual widths, first use the inclination-independent necessary width $w\le Db^4$ at $n\ge s_0/b$ from Stage 6/7. On the physical arc at small $x$, $q_c\le3+8x+O(x^2+\kappa^2)$ and $\ell_c=2+O(x^2+\kappa)$, so

$$
\Theta_i(x,w)\le\Theta_*(i)+8x+O(x^2+\kappa+w).
$$

Here $\Theta_*(i)=3+\cos^2i-4\cot^2i$ and $-\Theta_*(i)\sim 8u$. Since $\kappa+w=o(u)$, there are no visible event rays at $x<u/2$ for sufficiently small $b$. For $u/2\le x\le r_0$, with $r_0$ a fixed small positive label, $\partial_x\Theta_i$ is bounded above and below by positive constants. This follows by differentiating the exact impacts and using $\kappa^2/x^3=O(L^{-3})$. At fixed $x$ the width derivative $\Theta_w$ is bounded. The spherical potential has a unique near zero $x_e\sim u$, and every visible ray in this interval can be relabeled by $x_0$ via $\Theta_i(x,w)=\Theta_i(x_0,0)$. The graph satisfies $x=x_0+O(w)$ and $|x_v|\le Cw$ at fixed $\Theta_i$, with $v=\log w$. In particular this chart fixes the true visibility boundary at $x_0=x_e$. It is defined for all sufficiently small trial widths on either side of an event root, by the uniform $\Theta_x$ bound. A slight enlargement of $r_0$ accommodates the width-dependent chart edges. [Exact impacts and finite observer Jacobian](../stage30/normal_form.md)

## Uniform saddle clock and actual event widths

Write $\lambda^2=4r_c h(x)$, $h=x+\kappa^2/x^2$, $r_c=1+x$, and $k_1=4r_c^{3/2}x(1-\kappa^2/x^2)$. At $r=r_c$ the displaced potential is $-k_1w+O(w^2)$. Define $d=\sqrt{k_1}/\lambda$ and

$$
f(y)=\frac{2\lambda^2 y}{\lambda\sqrt{\lambda^2+4r_c y+y^2}+\lambda^2+2r_c y},
\qquad
A_\kappa(x)=\frac{4 f(R_s-r_c)f(R_o-r_c)}{d^2}.
$$

The same fixed-spin intercept enters Stage 34. Here the estimate must be uniform as $x$ tends to zero. On $x\in[u/2,r_0]$ and for $\epsilon_w=w/x^2\to0$, the exact two-leg Mino lapse satisfies

$$
\lambda\Lambda=\log\frac{A_\kappa(x)}w+o(1),\qquad
\lambda\Lambda_v=-1+o(1),\qquad
|\lambda\Lambda_x|\le\frac{C(1+|\log\epsilon_w|)}x.
\tag{3}
$$

For the value estimate, set $y=r-r_c=xY$, $p=(r_t-r_c)/x$, and $B_0=\lambda^2/x$. The exact polynomial divided by $x^3$ has coefficients $x$, $4r_c$, $B_0+O(x\epsilon_w)$, $O(\epsilon_w)$ and $-(k_1/x)\epsilon_w+O(x\epsilon_w^2)$ in descending order. These bounds also hold for one $\log x$ derivative at fixed $w$ after subtracting the spherical coefficients. The scaled derivative at the simple exterior turn gives $p=d\sqrt{\epsilon_w}+O(\epsilon_w)$, with $p_v/p=1/2+O(p)$ and bounded $\partial_{\log x}\log p$ at fixed $w$. The quartic and its first two derivatives are positive beyond the turn after the linear root factor is removed. Both $B_0$ and $d$ are bounded above and below in this domain.

Split each scaled leg at $Y_m=\sqrt p$. In $p\le Y\le Y_m$ use $Y=p+t^2$. The quotient of the polynomial by $t^2$ has the first two coefficients $2B_0p[1+O(p)]$ and $B_0+O(p)$, and the remaining coefficients are bounded. Relative to $B_0(2p+t^2)$ the error is $O(Y_m)$. The resulting normalized lapse is $\log(2Y_m/p)+O(\sqrt p(1+|\log p|))$ on that part. For $Y\ge Y_m$, the deviation from the spherical polynomial $Y^2(B_0+4r_cY+xY^2)$ is relatively $O(\epsilon_w/Y^2+\epsilon_w/Y+x\epsilon_w)$ and gives $o(1)$ in the lapse integral. The spherical normalized outer lapse is $\log[f(R_j-r_c)/f(xY_m)]$ on leg $j$, with $f(xY_m)/(xY_m)=1+O(Y_m)$. Combining the two legs proves the first estimate in (3). In particular $A_\kappa(x)\asymp x^2$ throughout the near strip and $A_\kappa(x)\sim64x^2$ as $x\to0$ there.

For the slope, in the regularized $t$ integral let $A,B,C$ be the constant, quadratic and quartic coefficients of the root quotient, with sextic coefficient $x$. Then $A_v/A=1/2+O(p)$ and $B_v,C_v=O(p)$. The $A_v$ term, rescaled by $t=\sqrt{A/B}\,z$, converges to $-1/2$ on each normalized leg by the majorant $(1+z^2)^{-3/2}$. The other differentiated terms are $O(p(1+|\log p|))$ and the moving upper endpoint is negligible. This proves the second estimate. For the third, the root quotient has positive coefficients and their $\log x$ derivatives at fixed $w$ are bounded relative to each coefficient, uniformly in the stated domain. The upper limit $t=\sqrt{(R_j-r_c)/x-p}$ has logarithmic derivative $O(t)$ there, with bounded boundary contribution to $\lambda\Lambda$. Also $\partial_{\log x}\log(\lambda/\sqrt{x})$ is bounded. Differentiation under the regular integral then gives $|\lambda x\Lambda_x|\le C(1+|\log\epsilon_w|)$, as claimed.

The necessary width tube $w\le b^4d_{\tilde s}(X)$ for $\tilde s>0$ gives $w/x^2=o(1)$ uniformly in the entire visible near strip, since $X=x/b^2\ge L/2$ and $d_{\tilde s}$ is polynomial times $e^{-c\sqrt X}$. The same condition holds at the trial widths $A_\kappa(x_0)e^{-n\gamma_\kappa(x_0)\pm1}$, since $n\gamma_\kappa(x_0)\gtrsim\sqrt L$. The bounded observer phase has width derivative $O(w)$ at fixed $\Theta_i$ by the regular complementary polar amplitude. The polar period differs from $T_c(x)$ by $O(w)$ and has width derivative $O(w)$ in the fixed fold chart. Equation (3) shows that the $O(w)$ radial reanchoring contributes at most $O((w/x)(1+|\log\epsilon_w|))$ to a normalized lapse or width derivative. This is $o(1)$ uniformly. Including the phase correction, the event clock $E=\Lambda/T+\varphi_\sigma$ obeys

$$
\gamma_\kappa(x_0)\,E_v|_{\Theta_i}=-1+o(1).
$$

After reducing $r_0$, the two trial widths above bracket each exact event phase and each sign since the phase and integer offsets in $\gamma_\kappa(x_0)(E-n)$ are $O(\gamma_\kappa(x_0))<1/2$. The clock slope comparison applies on the connected small-width region, giving a unique near root. For all such roots $w\le Cx_0^2 e^{-n\gamma_\kappa(x_0)}$. On the part where $x_0\to0$, the phase offsets satisfy $O(\gamma_\kappa(x_0))=o(1)$, so the sharper relation is $w=A_\kappa(x_0)e^{-n\gamma_\kappa(x_0)}[1+o(1)]$. These steps use exact bin width coarea rather than differentiating a cumulative estimate.

## Full-shell boundary Laplace layer

In fixed $x_0$ and within-bin phase the one-sign screen density is

$$
\frac{S_o B_o}{\Theta_x(x,w)}
\frac{\Theta_x(x_0,0)}{\sqrt{\Theta_i(x_0,0)}}\,
\frac{w}{|E_v|_{\Theta_i}}.
$$

At the moving edge $\Theta_x(x_e,0)\to8$, $B_o\to8$ and $\gamma_\kappa(x_e)\sim2T_*\sqrt{x_e}$. Also $\gamma_\kappa'(x_e)\sim T_*/\sqrt{x_e}$ by differentiating the exact $\gamma_\kappa=2\sqrt{r_c h}\,T_c$. The radial Laplace length is $\ell_e=1/(n\gamma_\kappa'(x_e))\sim\sqrt{x_e}/(nT_*)$, and $\ell_e/x_e=O(L^{-1/2})$. For $x_0=x_e+\ell_e z$ at fixed $z>0$, $n(\gamma_\kappa(x_0)-\gamma_e)\to z$. The two launch signs and complete phase contribute equally at leading order. The square-root visibility denominator supplies $\ell_e^{1/2}\int_0^\infty z^{-1/2}e^{-z}\,dz=\ell_e^{1/2}\sqrt\pi$ after radial integration. Substitution of $A_\kappa(x_e)\sim64x_e^2$ gives (1).

For domination on $[x_e,r_0]$, $\gamma_\kappa'(x)\ge c/\sqrt x$ and $\Theta_i(x,0)\ge c(x-x_e)$. In the variable $t=n(\sqrt{x_0}-\sqrt{x_e})$ the near density divided by the prefactor and exponential in (1) is bounded by $C(1+t)^6t^{-1/2}e^{-ct}$, using the upper bound on $w$, the width slope and $n\sqrt{x_e}\to\infty$. This variable is proportional to $z$ at leading order on bounded intervals and provides the required tail for the local Laplace calculation. Outside the fixed near neighborhood, the inclination-independent far width bound and the positive screen-area band bound of Stage 7 give $O(e^{-c/b})$. Since $\gamma_e\to0$, $s$ stays bounded and $x_e\gtrsim b^2$, that area is negligible relative to (1). [Stage 7 positive area and far bounds](../stage7/全壳屏幕极限与尾部控制.md) · [Stage 9 wide-order width envelope](../stage9/整数单阶全壳的直接导数下界.md)

Under solid angle conditioned on the exact order, the same calculation gives the weak limit of the radial label:

$$
n\gamma_\kappa'(x_e)(x-x_e)\ \Longrightarrow\
\frac{z^{-1/2}e^{-z}}{\sqrt\pi}\,\mathbf1_{z>0}\,dz .
$$

The statement follows by inserting a bounded continuous radial test into the positive Laplace integral. The difference between the physical anchor $x$ and the fixed-fold reference $x_0$ is $O(w)$, which is $o(\ell_e)$ on the concentration layer since $n x_e^{3/2}e^{-n\gamma_e}\to0$. This makes the conditional radial layer in the moving subcritical regime narrower than the edge radius itself.

## The exponent shift and the fixed-angle rate

The exact spherical edge expansion is obtained by substituting $x=u$ in the observer potential. The model edge relation gives $c_i(i-i_*)=-8u+4\kappa^2/u^2$. At this $x$ the first-order visibility terms cancel. Writing $c_{ii}=\Theta_*''(i_*)$, the coefficient of $u^2$ left over is $6+4\cot^2 i_*+32c_{ii}/c_i^2$. The derivative of the visibility potential is $8+O(u+L^{-3})$. Thus

$$
x_e=u+K_e u^2+O(u^3+u^2L^{-3}),\qquad
K_e=-\frac{6+4\cot^2 i_*+32c_{ii}/c_i^2}{8}
=\frac{3-\sqrt3}{12}.
$$

The exact polar half-period has $\partial_q\log T_*=-1/12$ at $(a,\ell,q)=(1,2,3)$, and $q_c=3+8x_e+O(x_e^2+x_eL^{-3})$. Consequently

$$
\frac{\gamma_e}{2T_*\sqrt u}
=1-\frac{1+\sqrt3}{24}\,u+O(u^2+L^{-3}).
$$

The expression $O(L^{-3})$ includes the leading $\kappa^2/x_e^3$ term from the instability. It changes the scaled exponent by only $O(L^{-5/2})$. Multiplying the linear $u$ correction by $n\sqrt u=s\sqrt L$ yields the term in (2). The prefactor in (1) agrees relatively with the large-negative-$\nu$ prefactor of Stage 31 because $x_e/u\to1$. This proves the stated overlap and exponent-shift limits.

The same joint formula can be expressed with the Stage 31 fixed-subcritical rate evaluated at the actual moving angle. For $i$ sufficiently close to $i_*$ from below, its extremal visible minimum is at the inner extremal edge $x_{0,e}$ since the extremal instability increases near zero and is bounded away from zero farther out. Uniformly along the present joint limits,

$$
|x_e-x_{0,e}|=O(\kappa^2/x_e^2),\qquad
|\gamma_e-\Gamma_i|=O(\kappa^2/x_e^{5/2}),\qquad
n|\gamma_e-\Gamma_i|=O(L^{-5/2}).
$$

The first bound uses the exact spherical visibility difference and its transverse slope. The second follows from the radial instability formula, smooth period and the edge derivative of order $x_e^{-1/2}$. Hence $x_e$ and $\gamma_e$ in (1) can be replaced by $x_{0,e}$ and $\Gamma_i$ with relative error $o(1)$. This provides the connection to the fixed-angle logarithmic law without changing the joint regime $i\uparrow i_*$. [Stage 31 critical coefficient and negative model tail](../stage31/crossover_theory.md#model-tails-in-inclination) · [Stage 31 fixed-angle rate](../stage31/subcritical.md)

## Exact finite-spin area comparisons

The replay uses the independent Stage 34 separated solver to resolve the two event boundaries and integrate the geometric measure over both signs and its sampled visible sphere labels. It compares eighteen areas at $s=2$ on six spins between $b=0.025$ and $b=0.00078125$. The three paths are $L=b^{-1}$, fixed $\tau=0.10$, and fixed $\tau=0.45$. All recorded finest-to-previous quadrature changes are below $3.6\times10^{-7}$ relative. The ray solver reports no sampled width-clock reversals and the largest event residual is below $5.5\times10^{-12}$ turns. These convergence checks quantify numerical resolution on the sampled branch structure. [Reference solver](../stage34/reference.py) · [Raw comparison](results/negative_overlap.json)

The following comparisons use the three smallest-spin rows, all at $n=2560$. The last column keeps the finite edge coefficients, as defined below.

| Path | $\log(G_n/(b^6 C))$ | Actual exponent shift $2sT_*\sqrt L-n\gamma_e$ | Leading exponent shift from (2) | $\log(G_n/G_{\rm finite\ edge})$ |
|---|---:|---:|---:|---:|
| $L=b^{-1}$ | $-0.045974$ | $0.015453$ | $0.015455$ | $0.016575$ |
| $\tau=0.10$ | $-0.036827$ | $0.055278$ | $0.055293$ | $0.010740$ |
| $\tau=0.45$ | $0.102101$ | $0.248634$ | $0.248820$ | $0.006429$ |

The raw area ratio is still affected by finite endpoint amplitudes in these rows. Keeping the exact intercept $A_\kappa(x_e)$, regular sky factor, impact Jacobian, period and derivative at the edge gives the comparison

$$
G_{\rm finite\ edge}=
\frac{2 S_o(x_e,0) B_o(x_e,0) A_\kappa(x_e)\sinh\gamma_e}
{\sqrt{\Theta_x(x_e,0)}}\,
\sqrt{\frac{\pi}{n\gamma_\kappa'(x_e)}}\,e^{-n\gamma_e}.
$$

At the visibility fold the two phase intervals have offsets $t-1$ and $t$. Their sum of width weights integrated over $0<t<1$, times the exact inverse logarithmic slope $\gamma_e$, is $2\sinh\gamma_e$. Keeping this factor and the actual finite endpoint intercept improves the observed comparison. The finite-factor expression has the same relative asymptotic as (1), given that all the included coefficients have the limits proved above. Its finite-spin error here is a numerical comparison. The model-to-extremal exponent difference at the smallest spin is below $6.3\times10^{-8}$ on all three paths.

![Exact finite-spin areas against the critical model and the moving-edge approximation](results/negative_overlap.png)

For the numerical width floor $W=10^{-230}$, a bound linear in $W$ is available in these scenes. All rows have $45^\circ\le i\le47.04^\circ$, $L\ge29$, $0.0007<u<0.06$ and $\kappa\le1.6\times10^{-5}$. For $w\le W$ and $x<u/2$, use $\ell\ge2-x^2$, the upper bound $q\le3+8x+6x^2+10^{-8}$, and $-\Theta_*(i)\ge (8-4/L^3)u$. The last inequality follows from concavity of $\Theta_*$ below $i_*$ on this small angle interval. This region is invisible. For $x\ge u/2$, $h/x\le1+8/L^3$, so $B_o<70$. On $[u/2,1]$ the exact spherical derivative is at least 8, since it is $4h[\ell_c(1+\cot^2 i)+a(1+2/x)]/a$ and $\ell_c>0$. On $[2.2,3]$ it is below $-7$, since $\ell_c<-2.83$ and $\cot^2 i>0.8$. The width correction at $0<w\le W$ keeps the inner derivative above 7 and the outer derivative below $-7$. In the intervening interval $q>15.99$ and $|\ell|<2.85$ give $\Theta_i>7$. This bounds $\int_{\Theta_i>0}dx/\sqrt{\Theta_i}$ by 3, with the two transverse edge charges included. Using $S_o<0.002$ per sign on this band gives an omitted floor area below $10W$. This floor budget is separate from the quadrature checks and is small even relative to the $2.77\times10^{-199}$ sr last row.
