# Independent comparison of orbit, turning, and screen conventions

## Normal-band and instability identities

In units $M=E=1$, let $x=r_c-1>\kappa$, $a^2=1-\kappa^2$ and $\Delta_r=(r-1)^2-\kappa^2$. At fixed impact constants $\ell=L_z/E$, $q=Q/E^2$, put $P(r)=r^2+a^2-a\ell$ and $D=q+(\ell-a)^2$. For the physical spherical branch $P_c\ne0$, the equations $\mathcal R=P^2-\Delta_r D=0$ and $\mathcal R'=0$ imply $P_c=2r_c\Delta_c/x$ and $D=4r_c^2\Delta_c/x^2$. Differentiating with constants fixed gives

$$
\begin{aligned}
\frac{\mathcal R''(r_c)}2
&=4r_c^2+2P_c-D\\
&=4r_c\left(x+\frac{\kappa^2}{x^2}\right).
\end{aligned}
$$

Thus Gralla–Lupsasca's $\tilde\chi$ in Eqs. (43)–(44) is $(x+\kappa^2/x^2)/r_c$, and their growth exponent $\gamma$ is $\sqrt{\mathcal R''/2}\,T_c$ per polar half-period $T_c=2K/(a\sqrt{-u_-})$ on the spherical orbit. The exponent in their distance law is $2\gamma$ per fractional **full** polar period on the near-critical path. These are standard local identities. [Gralla–Lupsasca, §III and Eq. (74)](https://arxiv.org/html/1910.12873v2)

Write $r_c=1+x$ and $h=x+\kappa^2/x^2$. The critical curve in $(\ell,\sqrt q)$ has tangent $(\ell_c',(\sqrt{q_c})')$, with primes denoting $x$ derivatives. The established project map is affine in $w$ in those coordinates and has transverse vector

$$
u=\left(\frac{\sqrt{r_c}(2-x)}{2a},\,\frac{\sqrt{q_c}x}{2r_c^{3/2}}\right).
$$

For $q_c>0$, differentiate the critical constants to get $\ell_c'=-2h/a$ and $q_c'=4h(\ell_c+a(1+2/x))/a$. Hence the tangent–$u$ dot product vanishes by $x[a\ell_c+a^2(1+2/x)]=r_c^2(2-x)$. The vector is unnormalized. For a regular visible asymptotic branch $\Gamma(x)=(\alpha_c,\beta_c)$, $\alpha=-\ell\csc i$ and $\beta^2=q+a^2\cos^2 i-\ell^2\cot^2 i$. At $\beta_c\ne0$ the displacement vector per unit $w$ is

$$
s_w=\left(-\ell_w\csc i,\,\frac{q_w-2\ell_c\ell_w\cot^2 i}{2\beta_c}\right).
$$

With orientation chosen clockwise or counterclockwise as appropriate, the signed screen-normal distance is $\pm w\det(\Gamma',s_w)/|\Gamma'|+O(w^2)$ at fixed regular $x$. Shir–Hadar's screen **radial** displacement has same-label projection $w(2\ell_c\ell_w+q_w)/(2\rho_c)+O(w^2)$, with $\rho_c^2=\ell_c^2+q_c+a^2\cos^2 i$. Their derivative at fixed screen angle requires relabeling. The finite observer uses its own local solid-angle Jacobian. At $\beta_c=0$ the displayed $s_w$ is singular and the project uses the signed fold chart with $Z=\sqrt{\Theta_i}/b$ on each branch. [Stage 28 screen convention](../stage28/finite_methods_draft.md) · [Gralla–Lupsasca, §IV](https://arxiv.org/html/1910.12873v2) · [Shir–Hadar, Eqs. (69)–(75)](https://arxiv.org/html/2510.23753v2)

## Fractional librations, polar turns, and equatorial crossings

On a generic equator-crossing polar orbit ($q>0$), use a monotonically advanced phase measured in half-period units. Choose its origin so that the equator is met at the integers, the turns at the half-integers, and the initial phase is $q_\sigma$. The angular elapsed phase is $N=\Lambda/T$ where $\Lambda$ is the full fixed-endpoint two-leg Mino time and $T$ the half-period at the ray's actual impacts. Counting turns in the half-open path that excludes launch and includes arrival gives

$$
n=\lfloor N+q_\sigma+\tfrac12\rfloor-\lfloor q_\sigma+\tfrac12\rfloor,\qquad
|n-N|<1.
$$

For the same exact path, $n_{\rm GL}=\Lambda/(2T)$ by Eqs. (34)–(36), and the integer $m$ in their endpoint formula (or in Gralla–Lupsasca's exterior geodesic solution) counts the same turns with consistent endpoint conventions. Shir–Hadar Eq. (85) also explicitly integrates over $2T$. A difference of floors at integer phase gives the exact equator-crossing count for that path. Interleaving implies the difference from the turn count is at most one, and half-period endpoint shifts do occur. An $O(1)$ shift changes which individual event set is counted even when it vanishes in the scaled order. The disk lensing bands can also use a different radial termination. Exact equatorial rays have no nondegenerate polar turns. In a linear near-equatorial perturbation the Jacobi phase divided by $\pi$ is the continuous number of linearized half-periods along the chosen ray, and conjugate points are selected by linearized boundary conditions. [Gralla–Lupsasca, Eqs. (34)–(36)](https://arxiv.org/html/1910.12873v2) · [Gralla–Lupsasca, Eqs. (51)–(52)](https://arxiv.org/html/1910.12881v3) · [Shir–Hadar, Eqs. (82)–(86)](https://arxiv.org/html/2510.23753v2) · [Paugnat et al., Eqs. (65)–(67)](https://arxiv.org/html/2206.02781v3) · [González-Moya et al., Eqs. (57)–(58), (68)–(75)](https://arxiv.org/html/2610.21848v1)

## The two radial sectors and the two inclination variables

In the polar-critical family put $b=\kappa^{1/3}$, $x=b^2X$, $r=1+b^2Y$ and $w=b^4\delta$. Expand on a fixed compact set in $(X,Y,\delta)$ with $X>0$. If $L=-X^2+2/X+\delta$ and $B_2=8X-4/X^2$, the exact spherical constants and the band map give $\ell=2+b^4L+O(b^6)$ and $q=3+b^2B_2+O(b^4)$. Since $P(r)=2b^2Y+b^4(Y^2-L)+O(b^6)$ and $\Delta_r=b^4Y^2-b^6$, the common $4b^4Y^2$ cancels from $P^2-\Delta_r D$. This gives the established cubic directly:

$$
\frac{\mathcal R(1+b^2Y)}{b^6}
=4\left[(Y-X)^2(Y+X^{-2})-\delta Y\right]+O(b^2).
$$

The scaled coefficients are analytic in $b^2$ near zero after cancellation, yielding the compact uniform residual. This check concerns the unintegrated potential. Turning-point integration, event inversion, and unbounded labels require the earlier proofs.

Hod's inclination is an **orbit label** $c_{\rm orb}=\ell_c/\sqrt{\ell_c^2+q_c}$. On the critical family it satisfies

$$
\frac{c_{\rm orb}-2/\sqrt7}{b^2}=-\frac{B_2}{7^{3/2}}+O(b^2).
$$

At $c_{\rm orb}=2/\sqrt7$ the leading radius is therefore $x=2^{-1/3}\kappa^{2/3}$, as already given by Hod. By the observer's independent visibility condition $i=i_*+b^2\nu$, the same $B_2$ enters the screen through $\Theta_i/b^2=B_2+\Theta_*'(i_*)\nu+O(b^2)$, where $\Theta_*=3+\cos^2 i-4\cot^2 i$ and $\cos^2 i_*=2\sqrt3-3$. The orbit label and the observer inclination represent distinct measurements of this radial region. [Hod, §V Eqs. (27)–(31)](https://arxiv.org/pdf/1210.2486v1) · [Gralla–Lupsasca–Strominger, Eq. (3.48)](https://arxiv.org/html/1710.11112v2)

For the equatorial returns take $q=0$, $r=1+\kappa y$, $\ell=2+\kappa B$. Then $P=\kappa(2y-B)+O(\kappa^2)$ and $D=1+O(\kappa)$, giving

$$
\frac{\mathcal R(1+\kappa y)}{\kappa^2}=3y^2-4By+B^2+1+O(\kappa).
$$

The outer prograde critical values on this scaling are $B_c=\sqrt3$, $y_c=2/\sqrt3$. Since $\ell_{c,\rm eq}=2+\sqrt3\kappa+O(\kappa^2)$, inserting the polar-critical family into Chowdhury's equatorial offset gives $(\ell-\ell_{c,\rm eq})/\kappa=-\sqrt3+O(b)$, outside the positive equatorial scattering offset, while $q\to3$ also violates the equatorial equation. González-Moya et al.'s fractional $\epsilon=(\ell-\ell_{c,\rm eq})/\ell_{c,\rm eq}$ corresponds to $\chi_{\rm Ch}=\ell_{c,\rm eq}\epsilon/\kappa$; their leading fixed-$n_\phi\kappa$ tuning thus matches Chowdhury's $2\sqrt3/(e^{2\pi n_\phi\kappa}-1)$ in the same units. That comparison uses the same leading exterior phase and holds at fixed positive scaled azimuthal winding. At exact extremality, $\mathcal R=(r-1)^3(r+3)$ at $(\ell,q)=(2,3)$, and $\mathcal R=(r-1)^2[(r+1)^2-1]$ at $(2,0)$. The triple-root divergence itself is established prior work. [Chowdhury, Eqs. (26)–(40), (76)–(88)](https://arxiv.org/html/2610.02900v1) · [González-Moya et al., Eqs. (2), (7)–(23)](https://arxiv.org/html/2610.21848v1) · [Chen–Hsieh–Lee, §III](https://arxiv.org/html/2411.00458v2)

## Verification and scope

The standalone checker computes spherical constants by solving the two derivative equations and evaluates the unexpanded potential with 80-digit Decimal arithmetic. It records the two distinct scaled polynomials, the distinct orbit and observer inclination limits, exact phase-count comparisons using rational arithmetic, a numerical tangent test, and the failed transfer to a positive equatorial offset. Pointwise residuals are diagnostic. A separate analytic argument above gives the compact potential remainder. No convergence of an entire event integral, outward rounding, or independent verification of Stage 28's full proof is inferred from the sample data. [Code](verify_conventions.py) · [Raw replay data](results/convention_checks.json)
