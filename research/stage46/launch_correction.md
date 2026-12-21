# The observer launch correction and a fourth-order uniform remainder

Adopt the notation, hypotheses and tail truncation of the [finite-bin expansion](finite_bin_theory.md). The extension here accounts for both the displacement of the observer from the northern turn and the weak dependence of the phase weights on the radial label. Write

$$
V_*=2\sqrt3-3,\quad D_*=4\sqrt3,\quad K_*=K(V_*/D_*),\quad
d_0=\frac{1}{2K_*}\sqrt{\frac{8(1-V_*)}{V_*D_*}},\qquad
\varepsilon=A d_0\sqrt{\ell_e}.
$$

In this note $\varepsilon$ denotes a time correction, distinct from the geometric scale in the manuscript. It is of order $h^3$, and $d_0=0.36126343493\ldots$.

**Theorem 3.** Set $r=y+Au+h^3P_*(u)/B_t$ and $\sigma=\operatorname{sgn}u$. Uniformly for real $y$,

$$
F_n(y)=\int_{-1}^1 p_e(u)\mathbf 1_{\{r>0\}}
\left[\left(1-\frac{A\delta u}{2}\right)G(r)
 +\delta C(r)+\frac{\sigma\varepsilon}{\sqrt\pi}(2-3e^{-r})\right]\mathrm du
 +O(h^4).
$$

The formula is a signed asymptotic approximation. For example, its far-right limit differs from one by at most order $h^4$. At $y=Av$ for bounded $v$, the leading contribution of the last term alone is $-\varepsilon(1-|v|)_+/(2\sqrt\pi)+O(h^4)$. It is concentrated near the fold. The full correction is needed to reach the stated accuracy at fixed positive thresholds.

## Proof

### The joint law through order three

At the spherical label $x$, write $W=-a^2u_-$, $V=u_+$, $D=W+a^2 V$ and $m=a^2V/D$. The northern-turn parametrization is $\cos\theta=\sqrt V\operatorname{cn}(2K(m)d\mid m)$. Thus $\sin\chi=\sin i\sqrt{\Theta_i}/\sqrt{V(W+a^2\cos^2 i)}$ gives $d=F(\chi\mid m)/(2K(m))$. Since $\Theta'_e=8+O(X)$ and $\sin^2 i=1-V_*+O(X)$, we have

$$
d(x)=d_0\sqrt{\ell_e z}\,[1+O(h^2 P(z))].
$$

From the explicit radial factors of Eqs. (C1)–(C2), $F_c(R-r_c)=4x[1-\sqrt x\sqrt{1+4/(R-1)}+O(x)]$ and $d_c^2=1+O(x)$. These expansions persist under a log derivative at fixed spin, expanding the square roots at nonzero finite endpoints. Consequently $X\mathcal A'_e/\mathcal A_e=2-T_* B_R h+O(h^2)$. The differentiated integral in Step 3 of the earlier proof also gives $XI'_e=-2T_* B_R h+O(h^2)$.

In the density, the extra radial factor is $-A\delta B_R z$. Expanding $-\gamma(x)(u-\sigma d)+\gamma_e u$ gives $-A\delta uz+2\varepsilon\sigma\sqrt z+O(h^4P(z))$. Since both $\mathbb E_{p_e}u$ and $\mathbb E_{p_e}\sigma$ are $O(h)$, the only third-order term in the normalizer is $-A\delta B_R/2$. The joint density at $(z,u)$ is therefore

$$
g_0(z)p_e(u)\left[1+\delta a(z)
 +A\delta\left(\frac{B_R}{2}-(B_R+u)z\right)
 +2\varepsilon\sigma\sqrt z+O(h^4P(z))\right].
$$

All density remainders in this proof are absolutely integrable with the indicated weights.

### Radial transport

The intercept variation divided by $B_t$ is $(-3+AB_R)\delta z+O(h^4 zP(z))$. The change in $-\tau(x)h^3u/B_t$ from its edge value contributes $A\delta uz+O(h^5 zP(z))$. Use the increasing coordinate

$$
q=z+\delta b_1(z)+A\delta(B_R+u)z.
$$

It is increasing on the retained logarithmic interval for sufficiently small $h$. Its derivative is $1+O(h^2(1+z))$ there. The time becomes

$$
Y=q-Au-\frac{h^3}{B_t}P_*(u)+\sigma\varepsilon\sqrt q+R,\qquad
|R|\le C(h^4q+h^5)P(q).
$$

This uses $\sqrt{z/q}=1+O(h^2 P(q))$, $P_x(\sigma d)=O(d)$ and the smooth $O(X)$ perturbation of the terminal primitive. The additional transport of $g_0$ by the linear dilation in $q$ contributes $A\delta(B_R+u)(q-1/2)$ in the density ratio. Thus the $B_R$ term cancels. With $a_1(q)=1/16+q-3q^2/4$ the transported density is

$$
g_0(q)p_e(u)\left[1+\delta a_1(q)-A\delta u/2
                    +2\varepsilon\sigma\sqrt q+O(h^4P(q))\right].
$$

The use of a relative dilation ensures the error bound also holds at arbitrarily small $q>0$.

For $q\le1$, a change in the indicator due to $R$ requires
$|q+\sigma\varepsilon\sqrt q-r|\le C'(h^4q+h^5)$. Split this into two sets by doubling the larger term. For the $h^5$ tolerance hold $q$ fixed. On each sign $r'(u)\asymp A$ gives an integrated cost $O(h^5/A)=O(h^4)$. For the $h^4q$ tolerance, the same estimate applies when $\sqrt q\le2\varepsilon$. Otherwise put $t=\sqrt q$. The derivative of $t^2+\sigma\varepsilon t$ is at least $t$, so two admissible values $t_1<t_2$ satisfy $(t_2-t_1)t_2/2\le C''h^4 t_2^2$. Since the density in $t$ is bounded, this costs $O(h^4)$. For $q\ge1$ the derivative in $q$ is bounded away from zero and the unit-interval estimates sum against the exponential tail. The remainder can therefore be discarded at uniform cost $O(h^4)$.

### The small negative-sign turn

The remaining inequality is $t^2+\sigma\varepsilon t\le r$, $t\ge0$. For $r\ge0$ the upper endpoint is $\sqrt{r+\varepsilon^2/4}-\sigma\varepsilon/2$. For $-\varepsilon^2/4\le r<0$ the negative sign can still contribute, over a length at most $\varepsilon$. Integrating in $u$ bounds that exceptional term by $O(\varepsilon^3/A)$. For positive $r$ the difference between $\sqrt{r+\varepsilon^2/4}$ and $\sqrt r$ is bounded by $\varepsilon^2/(4\sqrt r)$. Its integrated effect is $O(\varepsilon^2/\sqrt A)$ because the range in $r$ has length $O(A)$.

Expanding the integral of $2e^{-t^2}/\sqrt\pi$ about $\sqrt r$ now contributes $-\sigma\varepsilon e^{-r}/\sqrt\pi$ beyond $G$. The error of the linear Taylor step is uniformly $O(\varepsilon^2)$, using the smooth extension to negative $t$ if necessary. Evaluating all density corrections at the original endpoint costs $O((\delta+\varepsilon)\varepsilon)$ since their $t$ densities are bounded. The launch term in the density integrates to $2\varepsilon\sigma(1-e^{-r})/\sqrt\pi$. Combining the two gives Theorem 3. For bounded $v$, replacing $p_e$ by $1/2$ and $e^{-r}$ by one in this last correction costs $O(h^4)$. The sign integral over $u+v>0$ is $(1-|v|)_+$, and the shift in that cutoff is $O(h^2)$.

## A more sensitive test at the finite intercept

At $y=0$, $P_*(0)=0$ and $P_*(u)/u$ is bounded on $0<u<1$. Divide by the finite-width leading term and expand to get

$$
\begin{aligned}
\frac{F_n(0)}{(2/3)\sqrt{A/\pi}}={}&1-\frac{3\gamma_e+A}{5}
 +\frac{\gamma_e^2}{21}+\frac{\gamma_e A}{7}+\frac{3A^2}{70}
 +\frac{\delta}{16}
 +\frac{3}{4\tau_e}\int_0^1\frac{P_*(u)}{\sqrt u}\,\mathrm du\\
 &-\frac34d_0\sqrt{A\ell_e}+O(h^3).
\end{aligned}
$$

The first three quadratic coefficients use the $u^{1/2}$-weighted moments $3/5$ and $3/7$ together with the normalization of $p_e$. The last displayed term has order $h^{5/2}$ relative to the leading term. Keeping exact $A$ here matters, since replacing it by $T_* (s\tau_{\rm edge}/n)^{1/3}$ changes the quadratic coefficient. The [comparison script](refined_cdf.py) uses no fitted constants.

## A positive probability law for use at finite order

The signed terms in Theorem 3 are useful for interpreting the physics. For simulation or evaluation of a probability, a normalized version can be constructed directly in the transported coordinates. Define

$$
w(q,u)=\delta a_1(q)-A\delta u/2+2\sigma\varepsilon\sqrt q,\qquad
\mathrm d\mu_+=\frac{g_0(q)p_e(u)}{\mathcal N}
  [1+w(q,u)/2]^2\,\mathrm dq\,\mathrm du,\qquad q>0,\quad |u|<1,
$$

where $\mathcal N$ is the integral of the numerator. Use the random variable

$$
Y_+=q+\sigma\varepsilon\sqrt q-Au-h^3P_*(u)/B_t.
$$

**Corollary.** Its law is continuous, has total mass one and has Kolmogorov distance $O(h^4)$ from $Y$. In fact $\int g_0p_e w=O(h^4)$ by the centered $a_1$ and odd phase factors, and $\int g_0p_e w^2=O(h^4)$ by finite Gamma moments. Hence $\mathcal N=1+O(h^4)$, and this replacement changes the transported measure in integrated absolute value by $O(h^4)$. The threshold estimate in the proof above applies unchanged. At each fixed $u$ the preimage of a point in $\sqrt q$ contains at most two points, which proves continuity. This positive completion is one convenient choice at the order of the uncomputed remainder.

For the ordinary arrival-time CDF, let $d=\mathsf t-n\tau_e$ be a centered observation time. Reversing the signed deficit gives

$$
\Pr(\mathsf t-n\tau_e\le d)=
1-\mu_+\left\{Y_+\le \frac{-X^{3/2}d-I_e}{B_t}\right\}+O(h^4).
$$

For the exact deficit CDF the identity uses its left limit at the threshold. Continuity of the approximation makes the same uniform estimate valid for that left limit. In particular the small onset probabilities correspond to the **late** side of the time distribution. The subtraction of two large absolute times can be avoided by specifying $d$ directly.

In [probability.py](probability.py) the density polynomial in $t=\sqrt q$ is the square of a quartic. Its nine moments over the allowed interval reduce to differences of lower incomplete gamma functions of orders $(j+1)/2$ divided by $\sqrt\pi$ for $0\le j\le8$. The phase quadrature splits at $r=0$ and, on the negative sign, at $r=-\varepsilon^2/4$. This retains both roots at the small negative-sign turn.
