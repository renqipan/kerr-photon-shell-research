# Uniform finite-spin error bounds for the arrival-time distribution

## Finite theorem

Use the unmasked two-leg exterior return, both polar signs, an observer on the ZAMO sky at $R_o=30$, and the sphere $R_s=10$. Condition on the exact polar order. Fix $s=2$, $\tau_{\rm edge}=0.45$, $b=2/n$, $\kappa=b^3$ and the corresponding inclination of the [finite-order calculation](../stage46/finite_bin_theory.md). Let $X=x_e$, $h=\sqrt X$, $\ell_e=1/(n\gamma'_e)$, $\delta=\ell_e/X$, $B_t=-h^3\tau'_e/\gamma'_e$, $c=h^3/B_t$, $A=c\tau_e$, and

$$
D_t=h^3(n\tau_e-\mathsf t),\qquad
Y=(D_t-I_e)/B_t,\qquad F_n(y)=\Pr(Y\le y).
$$

Let $S_n$ denote the signed formula in [Theorem 3](../stage46/launch_correction.md) with its remainder omitted and $F_{+,n}$ the normalized positive law in the same note. The following are upper bounds on the **supremum over all real thresholds**. They use exact real integrals for both approximations. The signed estimate can also be used for the complementary arrival-time CDF by reversing the deficit, since both approximations are continuous.

| $n$ | $\kappa$ | $\sup_y\lvert F_n-S_n\rvert$ | $\sup_y\lvert F_n-F_{+,n}\rvert$ |
| ---: | ---: | ---: | ---: |
| 2560 | $4.76837158203125\times10^{-10}$ | $1.921\times10^{-5}$ | $1.886\times10^{-5}$ |
| 10240 | $7.450580596923828125\times10^{-12}$ | $2.888\times10^{-6}$ | $2.910\times10^{-6}$ |
| 40960 | $1.16415321826934814453125\times10^{-13}$ | $4.455\times10^{-7}$ | $4.551\times10^{-7}$ |

Thus on this **three-point set** either error is at most $0.673\,n^{-4/3}$, and also at most $0.774\,X^2$. The constants are computed separately at the three finite spins. Extending them to intermediate parameters, other inclination paths or a source mask would require another bound. The [machine-readable budgets](results/remainders.json) record the components before rounding. These estimates include the neglected physical sky, the width-to-clock reduction, the transported density, the difference of the two time maps, and, for the signed formula, evaluation of its expansion in the small launch displacement.

### Certified threshold probabilities

The [interval quadrature](onsets.py) additionally evaluates $S_n$ at $0$ and $(8-I_e)/B_t$. The following intervals include its quadrature error and the uniform bound. Both probabilities refer to the **late** side in arrival time.

| $n$ | $\Pr(D_t\le I_e)$ | $\Pr(D_t\le8)$ |
| ---: | ---: | ---: |
| 2560 | $[0.09759133,0.09762975]$ | $[0.27407726,0.27411568]$ |
| 10240 | $[0.08101642,0.08102220]$ | $[0.22174986,0.22175565]$ |
| 40960 | $[0.06613636,0.06613726]$ | $[0.17918650,0.17918740]$ |

These intervals also enclose the **Kolmogorov distances** to the uncorrected Gamma law when the deficit is centered and scaled by $(I_e,B_t)$ and $(8,4)$, respectively. The [global comparison](distance.md) proves this by controlling both signs of the discrepancy away from the intercept. The earlier [boundary integrations](../stage46/validation/validation.md) all fall inside these intervals. The comparison is a consistency check. Neither those numerical values nor a fitted probability enters the proof.

## 1. From the physical event to a finite change of radial label

The [tube reduction](tube/reduction.md) proves that replacing the physical event by the positive spherical law restricted to $0\le z=(x-X)/\ell_e\le32$ costs at most $10^{-14}$ in CDF, including normalization. Its proof brackets the event in log width and compares threshold decisions directly. The radial label $x$ is the spherical fold label. The physical anchor can differ from $x$. In the following calculation $u\in(-1,1)$, $\sigma=\operatorname{sgn}u$, $d(x)$ is the launch phase displacement and $P_x$ is the mean-free spherical time primitive. Write $J(x)=I(x)/x^{3/2}$, where $I$ uses the two fixed radial endpoints.

Instead of estimating a large linear lapse by a uniform time displacement, transport the radial density by the **finite** lapse itself. At each $u$ set

$$
\begin{aligned}
q&=c\{(n+u)[\tau_e-\tau(x)]+J(x)-J(X)\}
   =z[f(z)+u k(z)],\\
q_z&=F(z)+u K_1(z),\qquad
F=(zf)',\quad K_1=(zk)'.
\end{aligned}
$$

Here $q$ denotes a new integration coordinate, distinct from the Carter impact. The divided differences are continuous at zero. The checks establish $f>|k|$ and $F>|K_1|$, with $q_z>0.751$ and $q(32,u)>27.54$ in all cases. With this variable the spherical time is exactly

$$
Y_{\rm sph}=q-Au-cP_x(u)+\sigma c[\tau(x)d(x)+P_x(d(x))].
$$

Use the comparison variable $Y_0=q-Au-cP_*(u)+\sigma\varepsilon\sqrt q$, with $\varepsilon=A d_0\sqrt{\ell_e}$ from Stage 46. The reference measure and the linear density correction are

$$
\begin{aligned}
\mathrm d\mu&=p_e(u)g_0(q)\,\mathrm dq\,\mathrm du,\qquad
p_e(u)=\frac{\gamma_e e^{-\gamma_e u}}{2\sinh\gamma_e},\qquad
g_0(q)=\frac{e^{-q}}{\sqrt{\pi q}},\\
w&=\delta a_1(q)-A\delta u/2+2\sigma\varepsilon\sqrt q,\qquad
a_1(q)=1/16+q-3q^2/4 .
\end{aligned}
$$

The symbol $w$ in the remainder of this note is a density correction. The physical normal width has been integrated into the spherical law. Let $M_s=1+w$, $M_p=(1+w/2)^2$. The positive approximation is the distribution of $Y_0$ under normalized $M_p\mu$. Pushing $M_s\mu$ through $Y_0$ gives an intermediate signed measure which is expanded in Sec. 5 below.

## 2. Enclosing the density defect before normalization

Let $\Theta_{\rm sec}=\Theta_i(x,0)/(x-X)$ with its removable endpoint, and set $L=\log[(S_o B_o)\mathcal A\gamma/\sqrt{\Theta_{\rm sec}}]$ at zero width. Up to a positive constant independent of $q,u$, the spherical density divided by $\mu$ is $\exp(\mathcal L)$ on the transported core, zero elsewhere, with

$$
\mathcal L=L-L_e-(n+u)(\gamma-\gamma_e)+q+
  \tfrac12\log(f+uk)-\log(F+uK_1)+\sigma\gamma d .
$$

Indeed $\sqrt{q/z}$ comes from the fold and $1/q_z$ from the change of variable. Cancellation before interval evaluation is important. Write $\rho(v)=\log(1+v)-v$, $q_0=zf$ and define

$$
\begin{aligned}
R_0&=L-L_e+q_0-n(\gamma-\gamma_e)+\tfrac12\log f-\log F-\delta a_1(q_0),\\
R_1&=zk-(\gamma-\gamma_e)+k/(2f)-K_1/F+A\delta/2
           -\delta zk(1-3q_0/2).
\end{aligned}
$$

Rescale the spherical density by $e^{-C}$ with $C=R_0(0)+\alpha\delta^2$. Any such constant cancels in the normalized law. The values $\alpha=1/2$ for the signed comparison and $1/5$ for the positive one were chosen to balance the two signs of the interval defect after an initial computation. This choice does not modify the approximation. For the rescaled log density $\mathcal L-C=w+R$ the exact identity is

$$
\begin{aligned}
R={}& R_0-C+u R_1+\tfrac12\rho(uk/f)-\rho(uK_1/F)
 +\tfrac34\delta(uzk)^2\\
 &+\sigma\sqrt z\left[\gamma\,d/\sqrt z-2\varepsilon\sqrt{f+uk}\right].
\end{aligned}
$$

We enclose $\rho(v)=-v^2\int_0^1 t/(1+tv)\,\mathrm dt$ using the range of $1/(1+tv)$ times $1/2$. The two pointwise defects follow from

$$
e^{w+R}-(1+w)=R+(w+R)^2\int_0^1(1-v)e^{v(w+R)}\,\mathrm dv .
$$

For the positive law also subtract $w^2/4$. In each case the exponential factor is bounded by its full range between the endpoints.

Divide $\sqrt z$ into 512 equal cells on $[0,\sqrt{32}]$ and each sign into eight phase cells. In each rectangle use the exact $p_e$ integral over an outward extension of its phase interval. The radial mass is bounded by $G(q_{\max})-G(q_{\min})$, $G(q)=\operatorname{erf}\sqrt q$, using endpoint bounds from monotonicity in $z$. Multiply this product by the positive and negative parts of the interval defect separately. Sum to obtain $D^+$ and $D^-$ for each model. Outside the transported core use the common upper tail $T_{\rm tail}$ obtained by integrating

$$
g_0(q)\left[1+\delta/32+A\delta/4+
  \varepsilon\sqrt q+\delta q/2+3\delta q^2/8\right]^2
$$

from the certified lower bound of $q(32,u)$ to infinity. This dominates both absolute target densities after integration against $p_e$. The moments use integration by parts for the Gaussian in $\sqrt q$. This charge is below $7.0\times10^{-13}$ in all three cases.

Let $V$ denote the rescaled spherical measure, $M$ a target measure and $P=V(B)/V(\mathbb R^2)$ for any measurable decision $B$. With $D=V-M$ the identity

$$
P-M(B)=(1-P)D(B)-P D(B^c)+P[1-M(\mathbb R^2)]
$$

avoids paying twice for normalization. The signed total is

$$
N_s=1-\frac{A\delta}2(1/\gamma_e-\coth\gamma_e)
    -\frac{2\varepsilon}{\sqrt\pi}\tanh(\gamma_e/2)\in(0.99,1).
$$

Here $\int g_0 a_1=0$. Hence the signed discrepancy is at most $\max(D^+,D^-+1-N_s)+T_{\rm tail}$. For $N_p=\int M_p\,\mathrm d\mu\ge N_s$, multiply the desired normalized difference by $N_p$ to cancel the last term in the identity. The resulting bound is $(\max(D^+,D^-)+T_{\rm tail})/N_s$. For this comparison extend the spherical decision outside the transported core by the model decision. There is then no further time-map charge on the missing tail.

## 3. Finite radial intercept and validated Taylor arithmetic

The [radial implementation](edge_jets.py) evaluates $J$ analytically. Write $r_c=1+x$, $\lambda^2=4r_c(x+\kappa^2/x^2)$, $y=r-r_c$ and $U(y)=\sqrt{\lambda^2+4r_c y+y^2}$. The time kernel is $(r^2+a^2)(r^2+a^2-a\ell)/\Delta$. In its partial fractions the polynomial part is $r^2+2r$ plus a constant. At horizon $1+\eta$ with $\eta=\pm\kappa$ the residue is $p_\eta=2(1+\eta)[2(1+\eta)-a\ell]/(2\eta)$. Subtraction at the spherical anchor and division by $y$ therefore give

$$
J=\sum_{R=10,30}\int_0^{R-r_c}
\left[-2r_c-2-y+
 \sum_{\eta=\pm\kappa}\frac{p_\eta}{d_\eta(y+d_\eta)}\right]\frac{\mathrm dy}{U(y)},
\qquad d_\eta=x-\eta .
$$

Set $s=U(y)-y$. Then $\mathrm dy/U=\mathrm ds/(2r_c-s)$ and $y=(s^2-\lambda^2)/(4r_c-2s)$. At the endpoint $Y_R=R-r_c$ put $s_R=U(Y_R)-Y_R$. The first terms integrate to $\lambda-U(Y_R)-2\log[(2r_c-\lambda)/(2r_c-s_R)]$. The pole integral of $\mathrm dy/[(y+d_\eta)U]$ is

$$
\frac1{D_\eta}\log
\frac{(s_R-d_\eta-D_\eta)(\lambda-d_\eta+D_\eta)}
     {(s_R-d_\eta+D_\eta)(\lambda-d_\eta-D_\eta)},\qquad
D_\eta^2=d_\eta^2+4r_c(\kappa^2/x^2+\eta).
$$

The interval checks separate the factors of the logarithm from zero. The near cancellation of the two poles is handled at high precision.

All Taylor coefficients here mean the derivative divided by its factorial. The program encloses the finite spherical functions $\gamma,\tau,J,L$ at $z=0$ and over each of 128 subintervals of $[0,32]$ using Arb series. For elliptic integrals it composes the scalar Taylor series of $K$ with $m(z)-m(z_0)$ after setting the constant of that difference to zero. It uses $E=(1-m)(K+2mK')$. The logarithmic prefactor uses the regularized secant of the observer potential. Its expression is the polynomial and reciprocal divided difference of the two impacts, so the fold endpoint never requires interval division by zero.

Because the poles are close, direct interval evaluation of low derivatives of $J$ loses substantial precision. For the box $[z_c-r,z_c+r]$ let $J_j$ be the coefficient at $z_c$ and $\mathcal J_N$ the interval bound on the highest coefficient throughout the box. Intersect each direct coefficient interval of order $i$ with

$$
\sum_{j=i}^{N-1}\binom ji J_j[-r,r]^{j-i}
 +\binom Ni\mathcal J_N[-r,r]^{N-i}.
$$

This is Taylor's theorem applied to $J^{(i)}/i!$. Merge the 128 covers coefficient by coefficient. For $f(z)=[Q(z)-Q(0)]/z$ the $j$th coefficient at a general $z$ is

$$
(j+1)\int_0^1 t^j\frac{Q^{(j+1)}(tz)}{(j+1)!}\,\mathrm dt.
$$

It lies in the merged interval of order $j+1$. The other divided difference $k$ is treated identically. This justifies dropping the leading series coefficient in both the edge jet and the whole-domain enclosure. For $F,K_1$ the series are differentiated instead. Interval operations on these coefficients give the edge coefficients of each of $f,k,F,K_1,R_0,R_1$ and an enclosure of its degree-14 coefficient on the entire radial domain. The resulting degree-13 Taylor polynomial plus degree-14 Lagrange remainder is evaluated by Horner's rule. The method does not use a sampled derivative as an extremum.

## 4. Moving a threshold from the spherical time to the model

At the same $q,u$ the time-map discrepancy is bounded by

$$
\Delta=\left|c[\tau(x)d(x)+P_x(d(x))]-\varepsilon\sqrt q\right|
       +c\sup_v|P_x(v)-P_*(v)|.
$$

In the notation of the tube proof let $H=Ta^2V$, so that $P_x$ is $H$ times the mean-free primitive of $C_m(v)=\operatorname{cn}^2(2K(m)v\mid m)$. Its mean is $(E/K-1+m)/m$. With $S$ the launch sine, the quotient $d/\sqrt z$ follows by bounding the integrand of the incomplete first-kind integral in the sine coordinate between $1$ and $[(1-S^2)(1-mS^2)]^{-1/2}$. The factor $S/\sqrt z$ is regular by the visibility secant. On $[0,d]$ use $1-(2Kd)^2\le C_m\le1$. These enclose the first term in $\Delta$ and the launch part of the density defect.

For the second term, on $0\le v\le1/2$ the amplitude satisfies $F(\chi\mid m)=2Kv$. Both $2v K_m$ and $F_m$ belong to $[0,K_m]$ and $F_\chi\ge1$. Therefore $|\partial_m C_m|\le K_m\le\pi/[8(1-m_{\max})^{3/2}]=D_m$ with $m_{\max}$ the larger upper endpoint for $m,m_*$. Reflection gives the rest of the period. For a reflected unit-period function, the mean-free primitive on this half period equals $v(1-2v)$ times the difference of its means on $[0,v]$ and $[v,1/2]$. Thus

$$
\sup_v|P_x(v)-P_*(v)|
\le\frac{|H-H_*^{\rm pol}|+2 H_*^{\rm pol}D_m|m-m_*|}{8},
$$

where $H_*^{\rm pol}=\lim H$ refers only to the angular amplitude in this section.

Hold $q$ fixed on one sign. The derivative of $Au+cP_*(u)$ is at least $a_0=A-cH_*^{\rm pol}>0$. For any threshold the sets of changes in either one direction have phase length at most $\Delta/a_0$ each. For a nonnegative weight a one-sided probability bound suffices. For a signed interval weight $[l,r]$ use $\max(0,r)+\max(0,-l)$ to cover both directions. On each radial cell take outer bounds in $q$ for the whole sign, bound $p_e$ by its maximum there, and integrate $g_0$ over this enclosing range. Overlap between adjacent enclosures only increases the charge. The positive-model time charge is divided by $N_s$ along with its density charge.

## 5. Explicit expansion of the signed measure

The remaining difference is between the intermediate signed time law and the explicit signed formula $S_n$. For $r=y+Au+cP_*(u)\ge0$ the admissible upper endpoint in $t=\sqrt q$ is $t_1=\sqrt{r+\varepsilon^2/4}-\sigma\varepsilon/2$. Thus $|t_1-\sqrt r|\le\varepsilon$. The Taylor error of $\operatorname{erf}(t)$ about $\sqrt r$ is at most $\varepsilon^2$ because its second derivative has modulus below two. The additional error from using the linear shift $-\sigma\varepsilon/2$ is bounded by $\varepsilon^2/(4\sqrt{\pi r})$. For the integrated bound use $\int_{r>0}r^{-1/2}\mathrm du\le2\sqrt{2/a_0}$, obtained by starting at the left end of the positive set.

The density correction in $t$ has absolute bound

$$
W_{\max}=\frac{2}{\sqrt\pi}
\left[\delta\left(\frac1{16}+\frac1e+\frac3{e^2}\right)
 +\frac{A\delta}2+\frac{2\varepsilon}{\sqrt{2e}}\right],
$$

by maximizing each power of $t$ times $e^{-t^2}$. Here $e$ is Euler's number. Using the unshifted upper endpoint for this correction costs at most $W_{\max}\varepsilon$. The negative sign can also admit $-\varepsilon^2/4\le r<0$, over length at most $\varepsilon$ in $t$. With $p_{\max}=\sup p_e$ the combined expansion charge is bounded by

$$
\varepsilon^2\left(1+\frac{p_{\max}}{2\sqrt\pi}\sqrt{2/a_0}\right)
 +W_{\max}\varepsilon+
 (2/\sqrt\pi+W_{\max})\frac{p_{\max}\varepsilon^3}{4a_0}.
$$

Integrating the retained terms gives precisely $S_n$, including the term $\sigma\varepsilon(2-3e^{-r})/\sqrt\pi$ on $r>0$.

### Error budget for the signed approximation

| $n$ | Density with normalization and tail | Threshold map | Expansion | Physical reduction |
| ---: | ---: | ---: | ---: | ---: |
| 2560 | $1.570\times10^{-5}$ | $2.772\times10^{-6}$ | $7.349\times10^{-7}$ | $10^{-14}$ |
| 10240 | $2.404\times10^{-6}$ | $4.144\times10^{-7}$ | $6.924\times10^{-8}$ | $10^{-14}$ |
| 40960 | $3.752\times10^{-7}$ | $6.358\times10^{-8}$ | $6.650\times10^{-9}$ | $10^{-14}$ |

Each entry is rounded upward independently. The totals in the theorem use the unrounded interval sums. At these points the largest charge is the radial and phase density comparison, so improving a clock inversion tolerance alone would have little impact.

## 6. Including the quadrature in the probability intervals

The [threshold calculation](onsets.py) avoids taking an ordinary floating-point CDF evaluation as an exact center. For $y=0$ the root of $r(u)=y+Au+cP_*(u)$ is zero. For $y=(8-I_e)/B_t$ it lies in $(-1,0)$. An iteration of $u\mapsto-y/A-P_*(u)/\tau_e$ gives a proposal, enclosed by the residual divided by $1-H_*^{\rm pol}/\tau_e$. Split at the root and at zero. On each nonempty piece $[a,b]$ with $r>0$, use 4096 panels with endpoints $a+(b-a)(j/4096)^2$.

At a panel midpoint enclose the elliptic amplitude by its first-integral residual, using $F_\chi\ge1$. Integer phase reduction is harmless by periodicity. The derivative of $P_*$ is $2K_*\sqrt{D_*}(1-m_*\sin^2\chi-E_*/K_*)$ and $|P_*''|\le2K_*H_*^{\rm pol}$. Consequently both $r'$ and $r$ on the panel are enclosed by the mean value theorem. If the lower enclosure of $r$ is nonpositive, use the interval value of the right-hand integrand over the full panel, intersecting $r$ with $[0,\infty)$ by the exact root classification. A single endpoint of zero Lebesgue measure has no effect on the integral.

Otherwise use $G'=g_0$ and $C'=g_0a_1$ to get a derivative interval for the full signed integrand, including $p_e$. If its radius is $d$ and the panel width is $l$, the midpoint rule has error at most $dl^2/4$. Subtract the midpoint of the derivative interval times the centered coordinate before integrating the absolute error. Its integral vanishes by symmetry. Summing all Arb panels gives radii below $3.5\times10^{-9}$ before the physical CDF error is added. The [threshold data](results/onsets.json) keep these two errors separate.

## 7. Replay and independent checks

Run the following from the project root in the [pinned environment](../../reproducibility/requirements.txt). Assertions must remain enabled. The physical reduction and the analytic transport use 264-bit Arb arithmetic. The threshold quadrature uses 192 bits.

~~~sh
python3.12 -B research/stage49/tube/certify.py
python3.12 -B research/stage49/tube/width_check.py
python3.12 -B research/stage49/uniform.py
python3.12 -B research/stage49/onsets.py
python3.12 -B research/stage49/distance.py
python3.12 -B research/stage49/check.py
python3.12 -B research/stage49/tube/check_intercept.py
~~~

The [quick check](check.py) alone reads the saved enclosures and the Stage 46 numerical data, verifies the outward-rounded claims, and independently checks the log-density identity, the finite radial map and its derivative at 11 labels and four phases per order. It compares the actual interval with a separate floating computation, allowing $2\times10^{-10}$ numerical slack. At $n=2560$ near $z=31.99$ the midpoint differs by about $1.75\times10^{-9}$, well inside the local Taylor remainder. Using only the midpoint of that interval would invalidate this check. The [independent intercept test](tube/check_intercept.py) uses direct high-precision integration. Neither point test is a premise of the uniform proof. The [second width calculation](tube/width_check.py) also bounds the full positive width band through the radial root equation without the earlier far-width search.

The conditional probability bounds apply to the mathematical approximations. Rounding or discretization of a separate implementation must be added when quoting numerical probabilities from it. Only the two threshold pairs in Sec. 6 include a certified quadrature here.
