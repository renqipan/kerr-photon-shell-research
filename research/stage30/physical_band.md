# Physical membership and cutoff independence

## An exactly cutoff-independent high-order set

On the full common outward band with $0<w\le0.03$, $q_c\ge0$, $0<\kappa\le0.01$, use the existing Stage 6 global scattering root and coefficient comparison. For the outer turn, the exact radial polynomial in the physical displacement $r-r_t$ factors as $(r-r_t)[A+B(r-r_t)+C(r-r_t)^2+(r-r_t)^3]$, with $A\ge w/384$, $B>0$ and $C=4r_t>4$. Both legs reach the declared radii under the physical-turn restriction for this common band. Dropping the positive terms and extending both regularized legs to infinity gives

$$
\Lambda \le C_\Lambda w^{-1/4},\qquad
C_\Lambda=2\sqrt2\,384^{1/4}\,\frac{\Gamma(1/4)^2}{4\sqrt\pi}.
$$

The larger common band still satisfies the Stage 7 impact rectangle $|\ell|<7.2$, $0\le q<28$. In the polar period formula the maximum of the squared denominator is $a^2(u_+-u_-)=\sqrt{(q+\ell^2-a^2)^2+4a^2q}<144$. Thus $T\ge\pi/12$ throughout this band, so the Stage 21 width constant extends from 0.01 to 0.03. By the exact event count, $N=\Lambda/T\ge n-1\ge1/(2b)$ for $nb\ge1$ in the stated spin range. Consequently

$$
w\le D b^4,\qquad
D=989157765\quad\text{(rounded above)}.
$$

This is a global necessary bound on actual events. For any two fixed cutoffs $w_1,w_2\in(0,0.03]$, the selected high-order ray sets agree **exactly** when $D\kappa^{4/3}\le\min(w_1,w_2)$. The same solid angle and coefficient then apply. With cutoffs 0.003, 0.01 and 0.03 the common sufficient threshold is $\kappa\le(0.003/D)^{3/4}\simeq2.29822\times10^{-9}$. This threshold concerns membership only. It does not improve the earlier quantitative remainder or certify exact equality at $\kappa=10^{-3}$. The proof also applies to a cumulative clock floor $s\ge1$. A cutoff proportional to $b^4$ can clip the limiting model root and change the leading measure. For instance, choose a cutoff below $\delta_s(X_0)$ at a regular visible label. By continuity it removes the local event on an open interval of nearby labels at sufficiently small $b$. [Global turning and coefficients, §2](../stage6/全域显式常数与有限参数误差.md) · [Common-band impact rectangle, §2](../stage7/全壳屏幕极限与尾部控制.md) · [Directed width constant](../stage21/results/global_width.json)

This result also verifies that the high-order width tube fits inside the fixed physical cutoff in the uniform geometric theorem. On a compact model core, $r_t-r_+=b^2(Y_b-b)>0$, $r_t<10$, and $q_c\to3$. Only the parts with $\Theta_i\ge0$ are visible. Analytic continuation gives a smooth physical turn there. As the previous tail proof shows, the fixed-far part includes $x\asymp1$ and the throat part $x=O(\kappa)$ on the physical arc. Both have superalgebraically small selected screen area as $b\to0$. The intermediate tails and possible outer-fold event roots are charged by the full-band bounds in the critical theorem. [Full-band tails](../stage23/closure_proof.md#3-boundary-trace-and-physical-complement)

## Branch accounting

For positive compact $X,\delta$, the leading cubic has one root in each of $(-\infty,0)$, $(0,X)$ and $(X,\infty)$, by its signs at $-\infty,0,X,\infty$. Each root is simple, and the roots of the finite-spin quartic in the bounded transition chart continue them. The fourth root stays near $r=-3$. The interior positive scaled root is separated from the observer by the forbidden radial interval ending at the outer turn. It contributes no returning ray from these endpoints. At $w=0$ the double root is approached in infinite Mino time and supplies no finite-order returning ray.

For negative scaled width on the same compact transition family the exact impact $\ell$ decreases, $P$ increases, and $D=q+(\ell-a)^2$ decreases, since $\ell_c-a$ stays positive and $q$ decreases. On the original spherical ray $P$ is positive for all $r\ge r_+$ for small $b$ because its minimum is $P_+=2\kappa+x^2-\kappa^2-2\kappa^2/x>0$. The spherical potential is nonnegative throughout the exterior. The factorization is $y^2[y^2+4r_c y+4r_c(x+\kappa^2/x^2)]$ at $y=r-r_c$. The bracket is increasing in the exterior and is positive at the horizon because $\mathcal R(r_+)=P_+^2>0$. The negative perturbation therefore gives strictly positive exterior $\mathcal R$ and no return. This conclusion concerns inward displacements on compact transition sets.

On the declared impact rectangle the expanded radial potential for $r\ge10$ obeys $\mathcal R(r)>r^4-80r^2-28$, from $\ell^2+q<80$. At such radii a direct segment between 30 and 10 has bounded Mino length, hence bounded $n$. An initially outward ray cannot turn back at $r\ge30$ with those impacts. These paths do not contribute at $n\asymp b^{-1}$. The two observed polar signs on the exterior returning branch both contribute. Their sign-dependent event offsets are retained until the limit.

## Numerical verification and failure record

The standalone script solves the exact Kerr spherical equations and quartic from scratch with 48-digit mpmath, without calling prior project kernels. It checks stationary radii over four spins, seven physical event roots (including an observer-fold one-sided closure), and the direct determinant of the two sky slopes against the exact event Jacobian. It compares the radial lapse with the frozen spherical prediction and saves all roots and normalized densities. The three fixed cutoffs keep every sampled event, while the scaled cutoff $w=0.2b^4$ excludes those roots. The negative-width branch example has no real exterior turn, and the positive-width example has two real exterior roots with only the larger accessible from outside. The first script run failed to pass both bracket endpoints to mpmath's Anderson routine. The working version uses Newton proposals followed by exact potential and positive post-turn coefficient checks. The numerical results are point diagnostics. Full support and the cutoff independence in the stated asymptotic range follow from the analytic bounds. [Standalone code](verify.py) · [Raw numerical results](results/verification.json)
