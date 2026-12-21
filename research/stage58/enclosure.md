# Validating the quadratic error at fixed spin and order

This proof uses the [physical reduction](physical.md) and the [quadratic coefficients](../stage53/second_correction.md). All numerical inequalities here concern only the three scenes in that reduction. We bound the finite integrals directly, including the motion of the transmission boundary and the discrepancy from longitude averaging. No inference about a remainder constant is made by extrapolating a fit.

## 1. The finite spherical fields

Use the coordinates $x=X+\ell_e u^2$, $0\le u\le\sqrt{32}$ and $y=\mathcal Y(R)$, increasing inwards. Define $t=R-1=1/(y^2-1/4)$, $r=1+x$, $\lambda^2=4r(x+\kappa^2/x^2)$, $\gamma=\lambda T$ and

$$
W=\sqrt{(t-x)^2+4r(t+\kappa^2/x^2)},\quad
f_x(y)=\frac{2\lambda^2(t-x)}{\lambda W+\lambda^2+2r(t-x)},\quad
\rho=\frac{2y t^2}{(t-x)W}.
$$

Then $(\log f_x)_y=-\lambda\rho$. Let $y_c$ be the return-blocking transition at the given $x$. Its defining equation is $f_x(y_c)=e^\gamma f_x(y_1)$. To invert it put $U_1=1/(0.24-x)$, $B=2r+\lambda^2U_1$, $L=\sqrt{1+4rU_1+\lambda^2 U_1^2}$. Because $B^2-\lambda^2L^2=4r^2-\lambda^2$ and $f_x(y_1)=2\lambda^2/(B+\lambda L)$,

$$
U_c=U_1+\frac{2B}{\lambda^2}\sinh^2(\gamma/2)
-\frac{L}{\lambda}\sinh\gamma,\qquad
y_c=\sqrt{\frac14+\frac{U_c}{1+xU_c}}.
$$

For the exact subtracted azimuth $J_\phi$ and gap $J_D$ on a single radial leg use $v=W-(t-x)$, $l_v=-2/[x(v-2x)]$, $r_v=2r/(xv)$ and

$$
\begin{aligned}
q(v)&=\frac{\operatorname{artanh}(\kappa l_v)-\operatorname{artanh}(\kappa r_v)}{\kappa},\\
p(v)&=2\log\frac{v-2x}{v}+\log\frac{1-\kappa^2 l_v^2}{1-\kappa^2 r_v^2}
+2(1-a)q(v),\\
J_\phi&=-a[q(v)-q(\lambda)],\\
J_D&=W-\lambda+2\log\frac{2r-\lambda}{2r-v}-p(v)+p(\lambda).
\end{aligned}
$$

Indeed $\mathrm dt/W=\mathrm dv/(2r-v)$. The azimuthal integrand after subtraction is $-a[(1+2/x)t+x]/[(t^2-\kappa^2)W]$. For each pole $\eta=\pm\kappa$, the transformed denominator is $2(2r-v)(t-\eta)=(v-2x-2\eta/x)(v+2r\eta/x)$. Partial fractions give the displayed difference of inverse hyperbolic tangents. Subtracting twice this azimuth from the time residual of [Stage 52](../stage52/window.md#2-pairing-the-two-radial-poles) gives $J_D$, with the opposite sign for the residual of time because Stage 52 subtracts it from the linear term.

The [field code](annulus_fields.py) uses the complete spherical azimuth $\varphi$, gap $H=\tau-2\varphi$, and launch integrals $\varphi_d,H_d$ from the northern turn to the observer. The launch argument is the amplitude sine in [Stage 49](../stage49/tube/reduction.md#coverage-and-angular-representation), with $\sqrt{\Theta_i}=u\sqrt{\ell_e\Theta_{\rm sec}}$. The polar integrals of $\csc^2\theta$ are third-kind elliptic integrals with characteristic $-V/(1-V)$ and parameter $a^2V/D_\theta$, using the Stage 49 symbols $V,D_\theta$. At a disk crossing the azimuth and gap are

$$
\begin{aligned}
\Delta\phi&=(n+\sigma/2)\varphi-\sigma\varphi_d+J_\phi(x,30)+J_\phi(x,R),\\
D&=(n+\sigma/2)H-\sigma H_d+J_D(x,30)+J_D(x,R).
\end{aligned}
$$

Set $\delta=(D-D_{\rm c})/2$, $C_o=1-2\Omega_o$ and $\Psi=C_o\Delta\phi-\Omega_o D$. The moment's integrand contains $f(-\Psi)e^{im(\Psi+\delta)}$, with $f$ the longitude mask.

Define the sign-independent density factor

$$
b(u)=\frac{2(S_oB_o)(x,0)}{N_e}
\sqrt{\frac{\ell_e}{\Theta_{\rm sec}}}\,
\frac{\lambda^2 f_x(y_o)}{(1+x)^{3/2}x(1-\kappa^2/x^2)}
e^{-n(\gamma-\gamma_e)},\qquad N_e=G_{\rm fe}e^{n\gamma_e}.
$$

With $b_\sigma=b\lambda e^{-\sigma\gamma(1/2-d)}$ the unmasked disk density per sign is $A_\sigma=b_\sigma f_x(y)\rho$, before transmission. The reference density summed over signs is $4b f_x(y_0)\cosh[\gamma(1/2-d)]\sinh(\gamma/2)$. These factors follow from the exact $U$ Jacobian in the physical reduction. They include the factor $2u$ removing the fold singularity. Transmission equals $\mathcal T^2$ on $[y_0,y_c)$ and $\mathcal T$ on $(y_c,y_1]$.

## 2. Validated cycle mean

Replace $f(-\Psi)e^{im\Psi}$ by its constant coefficient $F_m$. We validate the resulting integrals with [tensor Gauss quadrature](mean.py). For a panel of length $l$, suppose the function is analytic and bounded by $M$ on all complex disks of radius $rl$ around the panel. The error of the $p$-node Gauss–Legendre rule is bounded by

$$
\frac{lM}{(2p+1)\binom{2p}{p}^2 r^{2p}}.
$$

This follows from the real Gauss derivative bound and Cauchy's estimate of order $2p$, applied to the real projection along the complex error. We use enclosing rectangles, positive quadrature weights, and 160-bit ball arithmetic after 264-bit geometry initialization.

At each real $u$ node split at $y_c$. On each side use radial panels of length at most $(y_{\rm left}-1/2)/7$, $p=18$, $r=0.7$. The bound on the radial integrand is $|f_x\rho|\exp|\Im J_D|$ for $m\le2$. The radial errors are propagated into the outer sum. The same proof with $p=22$ integrates the three [Stage 53 coefficient kernels](../stage53/second_correction.md) on each fixed transmission interval, using $J(R)=2y/(y^2-1/4)+4\log(y+1/2)-2\log(y^2-1/4)$. The moving-boundary term there is evaluated separately.

The outer $u$ rule uses 24 equal panels, $p=18$ and $r=1.1$. For each complex $u$ disk the radial integral continues on two straight paths terminating at the complex $y_c$. The program bounds the integrand on 16 closed fractions of each path and multiplies by its length. For a stable continuation we evaluate $\sinh(t)/t$ through degree 16 with a complex error rectangle of radius $10^{-25}$ in each component, valid for $|t|<1/4$ by the exponential series. All denominators in the calculation exclude zero and arguments of the radial square roots and logarithms have positive real part. The rationalized forms of $v$ and $2r-v$ avoid subtracting nearby interval values.

The analytic bounds on the outer lapse deserve attention because it is multiplied by $n$.

- The argument $x$ and the segment to $X$ stay in $0.0007\le\Re x\le0.0062$, $|\Im x|\le0.0001$. Cover this rectangle by 64 real strips with the full imaginary interval. The impact formulas give $|\ell-2|\le1.001|x|^2$. With $D_\theta,W_\theta,V$ as in Stage 49, the elliptic parameter has modulus below 0.1 and the characteristic has negative real part. The angular integral representations bound $|K|,|\Pi|,|\partial_{\rm char}\Pi|\le2$ and $|\partial_{\rm par}K|,|\partial_{\rm par}\Pi|\le1$.
- Differentiating $\varphi=(2a/x+a)T+2\ell\Pi/[(1-V)\sqrt{D_\theta}]$ with these bounds gives $1.001|x^2\varphi'|<6$ throughout the strips. The angular action identity $H'=(\ell-2)\varphi'$ extends by analyticity from the real interval. Consequently $|H-H(X)|\le6|x-X|$. This avoids independent subtraction of interval half-period gaps.
- On the outer rectangles the complex launch sine has modulus $S<0.08$. Writing the incomplete integrals in the sine coordinate along the segment from 0 to this argument bounds each by $2S$. Thus $|d|\le S$ and $|H_d|\le35S$ by the same rate formulas, using $|V|<0.51$, $\Re D_\theta>6$, $|D_\theta|<8$ and $|W_\theta|<7$. The reference sky power is continued in its positive-real-part branch. The remaining exponential and phase factors are bounded directly by their moduli.

The [mean ledger](results/mean.json) encloses the contributions on each side of the blocker before multiplying by $F_m$ or the transmission. The outer quadrature error per contribution is below $2\times10^{-22}$. The larger radial integration errors and interval evaluation widths are included in the exported balls.

## 3. Rigorous longitude charge at the fold

For each nonzero integer $k$ use the phase $\Phi=\Psi+\beta\delta$ with $\beta=m/k$. This absorbs the oscillatory radial gap into the phase, reducing the variation of the remaining amplitude. The Fourier coefficient is $F_{m-k}$. Fejér sums of $f(-\Psi)e^{im\Psi}$ are uniformly bounded and converge except at the finitely many window edges per radius slice. The following absolutely summable majorants justify passage to the limit.

At every $u$ integrate once in $y$ by parts. For each sign set $B=A_\sigma/\Phi_y$. With the transmission extended by zero, every rim or transmission jump contributes $(ik)^{-1}\Delta_j B e^{ik\Phi}$ at its moving endpoint, where $\Delta_j$ is left minus right transmission weight. On each side one also integrates $-(ik)^{-1}\partial_y B\,e^{ik\Phi}$ with its constant weight. The slope is positive throughout the proof. To evaluate it stably put $U=1/t$, $b_0=\kappa^2(1+1/x)$, $d_0=(1-a)^2$ and

$$
\begin{aligned}
R_D&=t(t+4+x)-2x-2b_0-d_0(1+2/x)
       -U[2b_0(x+2)+xd_0],\\
M&=C_o a(1+2/x+xU)-(\beta/2-\Omega_o)R_D,\\
B&=\frac{b_\sigma f_x(y)(1-\kappa^2 U^2)}{(1-xU)M}.
\end{aligned}
$$

These identities follow by differentiating the subtracted radial kernels. The [interval program](oscillation.py) checks $M>0$ and uses $(\log f_x)_y=-\lambda\rho$ for the derivative.

Parameterize each varying radial segment by its affine fraction. Subdivide the first segment into 12 equal fractions and the second into eight. For each endpoint or fixed fraction the remaining oscillatory integral has the form

$$
I_k=\int_0^{\sqrt{32}} b_1(u)e^{ik\psi(u)}\,\mathrm du ,
$$

where $\psi=\Phi$ along that path and $b_1=B$ or the radial derivative times the segment Jacobian and subinterval length. The signs and segments are treated separately. Bounds over closed fraction intervals are uniform in the integration parameter. For interior paths both the moving radius and the moving Jacobian are differentiated.

Use second-order real jets on 96 equal closed $u$ panels. The complete elliptic derivatives are enclosed by differentiating their integrands with $\sin^2\theta\in[0,1]$ and multiplying by $\pi/2$. Their constant terms use Arb complete integrals. For incomplete integrals set the sine argument to $Sv$, $0\le v\le1$, and differentiate at fixed $v$, keeping the factor $S$. This holds at $u=0$ by the continuous extension. For the paired horizon primitive compute derivatives using $w'/(1-\kappa^2w^2)$ for $\operatorname{artanh}(\kappa w)/\kappa$.

For each path the jets bound $M_0=\sup|b_1|$, $V_1=\int |b_1'|$ and $B_1=\sup_{\rm first}|b_1'|$. They also verify

$$
|\psi'(0)|\le1,\qquad \psi''<0,\qquad
\lambda_0\le-\psi''\le\mu_0\quad\text{on the first panel}.
$$

The lower bounds for $\lambda_0$ over all paths and frequencies exceed 11220, 45278 and 181668 respectively. Write $j=|k|$. Starting the tail at $b=v/\sqrt{j\lambda_0}+1/\lambda_0$ gives $|\psi'(b)|\ge v\sqrt{\lambda_0/j}$ while still inside the first panel. For $u\ge b$, monotonicity and one integration by parts bound the tail by $(2M_0+V_1)/(v\sqrt{j\lambda_0})$. The two endpoint contributions and the integral of the derivative of $1/\psi'$ combine to at most $2M_0/(j|\psi'(b)|)$. Choosing $v=2$ and bounding the initial segment by absolute value gives

$$
|I_k|\le \frac{M_0}{\lambda_0}+
\frac{3M_0+V_1/2}{\sqrt{j\lambda_0}} .
$$

A sharper bound uses $v=27/8$. On $0\le u\le v/\sqrt{j\lambda_0}$ freeze $b_1$ at zero and replace $\psi$ by $\psi(0)+\psi'(0)u-\lambda_0u^2/2$. The amplitude error integrates to $B_1v^2/(2j\lambda_0)$. The phase error costs at most $M_0(\mu_0/\lambda_0-1)v^3/(6\sqrt{j\lambda_0})$. Completing the square translates the short Fresnel interval by at most $1/\lambda_0$ in $u$, costing $2M_0/\lambda_0$. The remaining strip up to $b$ costs $M_0/\lambda_0$. The exponential series through degree 49 in $-it^2/2$, with remainder bounded in the integral by $v(v^2/2)^{50}/50!$, verifies $\left|\int_0^v e^{-it^2/2}\mathrm dt\right|<0.965$. Thus

$$
|I_k|\le
\frac{3M_0}{\lambda_0}+\frac{B_1v^2}{2j\lambda_0}
+\frac{M_0[0.965+(\mu_0/\lambda_0-1)v^3/6]+(2M_0+V_1)/v}
       {\sqrt{j\lambda_0}} .
$$

Sum each majorant with weight $|F_{m-k}|/j$ from the radial integration. The ranges $\beta\in[-2,0]$, $\beta\in[0,1]$ and $\beta=2$ suffice. For each path and range retain the smaller *summed* bound. Through $j=1024$ sum with intervals. Above $J=1024$, $|F_{m-k}|\le J/[\pi(J-2)j]$, so for each sign the tail with denominator $j^p$ costs at most $J^{1-p}/[\pi p(J-2)]$ for $p=1,3/2,2$. The [oscillation ledger](results/oscillation.json) includes rim, blocker and interior terms separately.

## 4. Physical ratios and residuals

Let $\bar N_m$ denote the cycle-mean numerator and $e_m$ the oscillation charge plus $10^{-11}$ for the physical reduction. Let $e_G=10^{-11}$. With $\bar Q_m=\bar N_m/G^s$ and $\bar c_m=\bar N_m/\bar N_0$, the triangle inequality gives

$$
|Q_m-\bar Q_m|\le\frac{e_m+|\bar Q_m|e_G}{G^s-e_G},\qquad
|c_m-\bar c_m|\le\frac{e_m+|\bar c_m|e_0}{\bar N_0-e_0}.
$$

The positive denominators are checked. The angle change is at most $\arcsin(e_m/|\bar N_m|)$ since both area normalizations are positive real. The [final calculation](bounds.py) adds each budget to the absolute discrepancy between the corresponding smooth quantity and its quadratic formula. This is done separately for the complex coefficient, its magnitude and its relative argument. For the latter two quantities the projection precedes the Taylor expansion and truncation. All retained phase intervals lie inside $(-\pi,0)$.

[Finite-order tables and replay](results.md)
