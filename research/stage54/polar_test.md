# Terminal interpolation at negative elliptic parameter

The [regression test](test_polar_terminal.py) compiles the actual [integer lookup](terminal.inc) for $M=256,384,1536$. It supplements the [closed-form zero-parameter check](test_terminal.py). The reference uses $V=0.45,0.721,0.53,0.5305$, $m=-V/7$ and unit longitude prefactor. It evaluates

$$
F(\chi\mid m)=(2t-1)K(m),\quad
P=\Pi(V,\chi\mid m),\quad
L=\sqrt{1-V\sin^2\chi}.
$$

Newton iteration proposes $\chi_0$. Since $1/F_\chi\le\sqrt{1-m}$, the certified amplitude radius is $\sqrt{1-m}\,|F(\chi_0\mid m)-(2t-1)K(m)|$. The 160-bit Arb reference uses the direct incomplete third-kind integral. Where $L>\cos(0.4)$ it also encloses $\arccos(\cos(0.4)/L)$. Where $L<\cos(0.4)$ the integer lower aperture must vanish.

Each table size uses 521 phase queries, including endpoints, adjacent dyadic values, 512 seeded random points and a reflected pair close to a visibility threshold. One table jointly encloses $V=0.53$ and $0.5305$. At each of the two threshold queries exactly one of those two parameters is visible, so the test requires zero lower aperture and strictly positive upper aperture. All 6,252 parameter and phase comparisons pass across the three sizes. These are finite regression checks. The [curvature argument](fixed_s_cap.md) supplies the continuum guarantee.

From the repository root with the [project dependencies](../../reproducibility/requirements.txt) and a C++17 compiler supporting signed 128-bit integers and undefined-behavior sanitization, run

~~~sh
python3.12 -B research/stage54/test_polar_terminal.py
~~~
