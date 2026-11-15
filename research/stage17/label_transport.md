# A label-transport obligation for a full-shell midpoint functional

The physical area and the total midpoint slice density are invariant under
smooth relabeling at a fixed event phase. The *absolute symmetrized*
midpoint functional is generally not. This matters when combining a
critical-fold main calculation with ordinary-label complementary patches.
The present numerical results keep those scopes separate.

Let $f_t(x)\ge0$ be a density on $I$, and define

$$
\mathcal E(f)=\int_0^1\int_I
\left|\frac{f_t(x)+f_{1-t}(x)}2-f_{1/2}(x)\right|dx\,dt.
$$

If $x=X(z,t)$, the transformed density is
$g_t(z)=f_t(X(z,t))X_z(z,t)$. Each phase-integrated mass, and in
particular its value at $t=1/2$, transforms correctly. But points with
the same $z$ at different phases need not have the same $x$, so the
absolute value above does not commute with that change of labels.

For an explicit counterexample take $I=[0,1]$, $f_t=1$, and

$$
T_t(x)=x+\frac{\varepsilon}{2\pi}(t-1/2)^2\sin(2\pi x),
\qquad 0<\varepsilon<1.
$$

These are increasing diffeomorphisms fixing the endpoints, with
$T_{1/2}=\mathrm{id}$. The original functional is zero. The pullback
density is $1+\varepsilon(t-1/2)^2\cos(2\pi x)$, whose functional is
$\varepsilon/(6\pi)>0$. Both its total area and midpoint mass are still
one. Thus a complementary original-functional number in one chart is
not automatically an enclosure of that expression in another chart.

There is a quantitative way to charge the difference. Use the midpoint
label to identify both domains, and write
$\rho_t=T_t^*f_t=f_t(T_t(x))T_t'(x)$ with $T_{1/2}=\mathrm{id}$.
The triangle inequality and $t\leftrightarrow1-t$ give

$$
|\mathcal E(\rho)-\mathcal E(f)|
\le\int_0^1\|T_t^*f_t-f_t\|_{L^1(I)}dt.
$$

Suppose $T$ is an increasing $C^1$ diffeomorphism of $I$ onto itself,
$\|T-\mathrm{id}\|_\infty\le d$, and
$\|T'-1\|_\infty\le e<1$. For $f\in BV(I)$,

$$
\|T^*f-f\|_1\le(1+e)d\,\operatorname{Var}(f)+e\|f\|_1.
$$

Indeed, for smooth $f$, Fubini gives
$\int_I|f(T(x))-f(x)|dx\le d\int_I|f'(y)|dy$:
the set of $x$ whose segment between $x$ and $T(x)$ contains a fixed
$y$ is the interval between $y$ and $T^{-1}(y)$, of length at most $d$.
Now split
$T'f(T)-f=T'[f(T)-f]+(T'-1)f$ and use $0<T'\le1+e$.
Approximation by smooth $BV$ functions proves the same inequality
with total variation. Consequently an atlas conversion can be bounded by

$$
|\mathcal E(\rho)-\mathcal E(f)|
\le\int_0^1\left[(1+e_t)d_t\operatorname{Var}(f_t)
+e_t\|f_t\|_1\right]dt.
$$

Endpoint motion requires an additional boundary charge, or a compatible
extension outside $I$; it is not omitted here by assumption. The inequality
as stated assumes endpoint-fixing maps of the same interval.

For this project, a critical fold label depends on both $x$ and $w$;
the event root makes it phase dependent. Full-shell work must specify
the chart branches and their phase-dependent interfaces, then certify
the corresponding transport and boundary terms if it seeks the same
global absolute functional. This stage does not yet provide those
transport certificates. It does certify an ordinary-label complementary
functional, and a fold-label main functional, separately.

This issue does not invalidate the stage-16 hybrid physical-area remainder
argument: that argument applies local BV control to the actual near-shell
area and charges the entire physical complement geometrically, without
identifying a full-shell inverse-phase or midpoint absolute functional.
