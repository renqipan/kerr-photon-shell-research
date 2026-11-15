# Explicit critical drift, prefactor comparisons and a leading minimum

This note supplies critical drift, period/screen comparisons and an
explicit leading-coefficient minimum. It does
not assert an effective power remainder for the complete finite-spin
area or fixed-source area. All interval constants below are produced
by `critical_constants.py` and `leading_lower.py`.

## 1. A compact normalized derivative calculation

Put $v=\log w$, $u=\log x$, $z=\kappa^2/x^2$, $h=x+z$ and
$r_w=w/h$. Work on the physical positive near branch with

$$
0<x,z\le2^{-10},\quad \kappa^2\le2^{-30},\quad
0<w\le2^{-20},\quad r_w\le2^{-10},\quad |i-i_*|\le2^{-10}.
$$

The exact observer expression is
$\Theta=\Theta_0+c_1w+c_2w^2$. Its coefficients are those in
stage 18, with $\eta_c=(1+x)^3(3-x-4z)/(1-\kappa^2)$ and
$\ell_c=(2-x^2+\kappa^2+2xz)/\sqrt{1-\kappa^2}$.
All coefficient expressions and their first three $u$ derivatives
are regular at the compact cube boundary $x=z=0$.

To bound $\Theta_{0,u^j}/h$, expand its nonconstant numerator as a
polynomial in $x,z$, keeping $K=\kappa^2$ fixed. The operator is
$\partial_u=x\partial_x-2z\partial_z$. For a monomial $x^az^b$,
its $j$th derivative is $(a-2b)^jx^az^b$. Divide by $h$ using
$q_h=x/h$:

$$
\frac{x^az^b}h=q_hx^{a-1}z^b\ (a\ge1),\qquad
\frac{z^b}h=(1-q_h)z^{b-1}\ (a=0,b\ge1).
$$

Collect equal monomials before interval evaluation. In particular
$8x/h+8z/h$ becomes exactly 8. This avoids a false degeneracy
from independently enclosing $q_h$ and $1-q_h$. Sixteen ratio
subintervals cover $0\le q_h\le1$. No extremum is inferred from
sampled states.

The exact positive near-branch derivative bound is
$\Theta_u=x\Theta_x\ge8h$. Let $B_j$ bound
$|\Theta_{0,u^j}|/h$ and let $C_{a,j}$ bound
$|\partial_u^jc_a|$. Define

$$
D_{j\ell}=C_{1,j}+2^\ell C_{2,j}W_{\max},\qquad
R=2^{-10},\quad W_{\max}=2^{-20}.
$$

Then $|\Theta_{u^jv^\ell}|/h\le D_{j\ell}r_w$ for $\ell\ge1$,
and $|\Theta_{u^j}|/h\le B_j+D_{j0}r_w$.

## 2. Third-order critical-label drift

At a fixed physical fold label $Z$, implicit differentiation gives

$$
\Theta_u u'+\Theta_v=0,
$$

$$
\Theta_u u''+\Theta_{vv}+2\Theta_{uv}u'
+\Theta_{uu}(u')^2=0,
$$

$$
\Theta_u u'''+\Theta_{vvv}+3\Theta_{uvv}u'
+3\Theta_{uuv}(u')^2+\Theta_{uuu}(u')^3
+3(\Theta_{uv}+\Theta_{uu}u')u''=0.
$$

Set $D_{20}^*=B_2+D_{20}R$ and $D_{30}^*=B_3+D_{30}R$.
Successive positive bounds are

$$
U_1=D_{01}/8,
$$

$$
U_2=[D_{02}+2D_{11}U_1R+D_{20}^*U_1^2R]/8,
$$

$$
U_3=[D_{03}+3D_{12}U_1R+3D_{21}U_1^2R^2
+D_{30}^*U_1^3R^2+3(D_{11}+D_{20}^*U_1)U_2R]/8.
$$

The interval calculation proves

$$
|\partial_v^j\log x|\le U_j\frac wh,
\qquad (U_1,U_2,U_3)\le
(0.4351411900,0.4355119484,0.4362547261).
$$

These constants are uniform in the root-to-label ratio and include
the critical observer edge $Z=0$ wherever it lies in the stated
physical cube. Six independent MP80 implicit-root differentiations
at two spins and three inclination offsets lie below these bounds.

For $b=\kappa^{1/3}$, $X\in[1/R_0,R_0^2]$, $w\le Db^4$,
$|\nu|\le1$, a sufficient growing-window condition is

$$
b^2\max(R_0^2,D,1)\le2^{-10}.
$$

Indeed $x,z\le b^2R_0^2$, $h\ge b^2$, $w/h\le Db^2$, and the
other cube restrictions follow. Hence
$|\partial_v^j\log x|\le U_jDb^2$ with an explicit polynomial
window condition. For $R_0=8$ and the conservative stage-18 extended
model width bound $D\le1391.261114444$, a sufficient **drift-only**
spin threshold is $\kappa\le5.8808092763\,10^{-10}$.
This threshold does not control the full radial-time, screen, or
relative-area error.

## 3. Explicit period and cancelled-screen comparisons

Let $P_{\rm fold}$ be the exact one-sign density per $dZ\,dw$ and
put $\widehat P=P_{\rm fold}/b$. Cancel $h/x$ between its numerator
and $\Theta_x$ before evaluating the compact cube. The resulting
denominator is $\Theta_u/h$, whose limiting value is exactly 8,
independent of $q_h=x/h$. The expression extends smoothly to
$x=z=\kappa^2=w/h=\Theta=0$, where it equals $P_*>0$.

`angular_screen_constants.py` evaluates that rational extension
with signed first-order dual intervals. Its cube is
$0\le x,z,w/h\le2^{-10}$, $0\le\kappa^2\le2^{-30}$,
$0\le\Theta\le0.1$, $|i-i_*|\le2^{-10}$, and $0\le q_h\le1$.
Every denominator is certified positive. The mean-value path keeps
$q_h$ at its actual physical value; the limiting value is independent
of this otherwise undefined ratio. The path need not satisfy
$\kappa^2=x^2z$ at intermediate points because the explicitly
defined smooth extension is enclosed on the entire larger cube.

For the period use

$$
T=\int_0^{\pi/2}\frac{2\,d\phi}
{\sqrt W\sqrt{1-m\sin^2\phi}},\qquad m<0.
$$

Bound its complete state derivative by 64 positive angular interval
slabs and 16 ratio boxes. This encloses the derivative integral.
With $\delta=\max(x,z,\kappa^2,w/h,\Theta,|i-i_*|)$, the result is

$$
|T/T_0-1|\le2.374149034\,\delta,\qquad
|\widehat P/P_*-1|\le8.838928168\,\delta.
$$

The signed state gradient also bounds first $v$ derivatives along
the exact critical chart. In addition to $u_v$ above,

$$
x_v=xu_v,\quad z_v=-2zu_v,\quad
(w/h)_v=(w/h)[1-(3q_h-2)u_v],\quad
(q_h)_v=3q_h(1-q_h)u_v.
$$

The fixed-label $\Theta$ and inclination have zero $v$ derivative.
Including the ratio derivative in the full state gradient gives

$$
|T_v|/T_0\le2.376166788\,w/h,\qquad
|\widehat P_v|/P_*\le8.846440242\,w/h.
$$

The first-derivative bounds additionally use the drift cube's
$w\le2^{-20}$ restriction. The six independent MP80 critical
checks also differentiate the exact period and cancelled screen
along their implicit observer solves. Six separate Arb identity
checks compare the normalized expression to the original fold
kernel. All pass.

On a window with $Z\le R_0$, $X\in[1/R_0,R_0^2]$ and $|\nu|\le1$,
the preceding sufficient smallness condition gives
$\delta\le b^2\max(R_0^2,D,1)$. These are explicit finite-parameter
zeroth and first-derivative prefactor expansions. Higher mixed
radial/event derivatives and uniform tails retain their own proof
obligations.

## 4. A computable positive leading minimum

For the critical model family $1\le s\le6$, $|\nu|\le1$, write
$G_\nu(X)=8X-4/X^2+C_i\nu$, with
$C_i=\Theta_*'(i_*)>0$. The coefficient is

$$
C(s,\nu)=2P_*\int_0^\infty
\frac{d_s(X_\nu(Z))}{-J_{0,v}(X_\nu(Z),d_s)}\,dZ,
$$

where $P_*>0$ is the exact one-sign limiting cancelled screen
density. This is the stage-8 normalization
$2P_*=4\pi T_0K_c$.

Choose the fixed physical model interval $1.8\le X\le2$.
The interval certificate verifies $G_{-1}(1.8)>0$, so its whole
image is visible for every $\nu\in[-1,1]$. Its image length has
the positive lower bound

$$
L_Z\ge\frac{g(2)-g(1.8)}
{\sqrt{g(2)+C_i}+\sqrt{g(1.8)+C_i}},\qquad g(X)=8X-4/X^2.
$$

On this interval $H=X+X^{-2}\le9/4$.
For $p\le1$ and $\sqrt p\le u\le1$ the model polynomial obeys

$$
Q_0\le(28+12H_{\max})u^2=55u^2.
$$

The two-leg model time therefore satisfies
$J_0\ge2\log(1/p)/(T_0\sqrt{55})$. Since $J_0=s\le6$,

$$
p\ge e^{-3T_0\sqrt{55}},\qquad
d_s=\frac{p^2(p+H)}{p+X}\ge p^2
\ge e^{-6T_0\sqrt{55}}.
$$

For $p\ge1$ these lower bounds also hold. The model derivative
comparison $0<-J_{0,v}\le J_0\le6$ gives

$$
\inf_{1\le s\le6,\,|\nu|\le1}C(s,\nu)
\ge\frac{2P_*L_Z}{6}e^{-6T_0\sqrt{55}}
\ge2.857818926579\,10^{-28}>0.
$$

This replaces a compactness-only minimum by a computable bound for
this **critical model coefficient**. It is conservative and does not
imply a useful full finite-spin relative amplitude. It is not a
minimum over all 103 finite parameter cases or over ordinary inclinations.

## 5. What is and is not closed

The finite benchmark now has a full-shell original midpoint cover,
including a far midpoint trace and a turning-strip coarea charge.
The critical label drift has explicit polynomial control through
order three. Period and normalized screen factors have explicit
zeroth and first-$v$-derivative comparisons, and the stated critical
leading model family has an explicit positive coefficient minimum.

A practical uniform power theorem still needs explicit mixed radial
derivative comparisons along that drifting chart, higher mixed
period and screen derivatives, event-inverse constants, growing-window
functional tail constants, and effective parameter restrictions
for every combined estimate. The finite benchmark tail is not a
uniform growing-window tail. The very small leading lower bound
also needs sharpening before the resulting relative amplitude
would be useful. The $\kappa^{1/6}$ rate remains conditional;
no full-shell effective exponent, amplitude, or threshold is
reported by this stage.
