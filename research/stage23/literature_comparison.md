# Targeted full-text comparison and attribution decisions

Five complete PDFs were downloaded and converted to text on 2026-11-17.
PDF and extracted-text hashes, byte counts and page counts are archived
in [the source inventory](results/full_text_sources.json). The PDFs and
full extracted texts are temporary reading inputs, not redistributed
repository artifacts. Page references below mean PDF pages. This is a
targeted full-text comparison, not an exhaustive priority search.

| Source and checked locations | What the source already establishes | Consequence for this manuscript |
|---|---|---|
| Pan and He, [2306.04253](https://arxiv.org/abs/2306.04253), Sec.2, pp.2–4, Eqs.(6)–(8); Kerr application later in the paper | Null-geodesic solution from the null Hamilton–Jacobi/Beltrami-type construction and explicit geodesic applications | Credit the parent solution method. Do not present standard Kerr separation or elliptic solvability as a new result of the certification work. |
| Gralla and Lupsasca, [1910.12873](https://arxiv.org/abs/1910.12873), Sec.VII, pp.13–17, Eqs.(81)–(90), (102)–(111) | Endpoint phases, turning-number conventions, exponentially accumulating images, demagnification, rotation and time-delay parameters | Their fractional orbit number is not our integer event index. Compare periods and endpoint offsets explicitly before importing a formula. The new absolute functional and finite interval budgets must be stated separately from the known high-order lensing structure. |
| Johnson et al., [1907.04329](https://arxiv.org/abs/1907.04329), Sec.2, pp.3–4, Eqs.(7), (11)–(14); Secs.3–4 | Half-orbit subrings, Lyapunov scaling, nested image widths, intensity and flux-ratio consequences under the stated emission assumptions | Attribute exponential subring narrowing. Our solid-angle and static-cap estimates do not include emissivity, absorption or radiative transfer and must not be described as a flux-ratio prediction. |
| Gralla, Lupsasca and Strominger, [1710.11112](https://arxiv.org/abs/1710.11112), pp.12–14, Eqs.(2.37)–(2.44), (3.2)–(3.10); AppendixA | Source-screen Jacobian structure, the near-extremal parameter $a/M=\sqrt{1-\epsilon^3}$, NHEKline screen limit and critical inclination near 47 degrees | The scaling $\epsilon=\kappa^{2/3}=b^2$ and the equation $3+\cos^2 i_*-4\cot^2 i_*=0$ are background, not new discoveries. Their near-ISCO orbiting source differs from our fixed-radius stationary finite source. |
| Hadar, Kapec, Lupsasca and Strominger, [2205.05064](https://arxiv.org/abs/2205.05064), pp.3–6, Sec.2, Eqs.(2.10)–(2.12); Kerr discussion in Sec.3 | Photon-ring critical regions, orbital Lyapunov growth, conformal structures and their wave/holographic interpretation | Coordinate-time Lyapunov exponents must not be identified with our Mino-time clock slope without the conversion. No quantum, holographic or microstate conclusion is part of this repository's theorem. |

## Notation reconciliation

The present half-polar-period normalization is $T=2K/\sqrt W$ and
the event equation is $\Lambda/T+q_\sigma=n+\mathbf1_{\sigma=+}-1/2+t$.
The full polar period is $2T$. Thus a fractional full-polar-orbit count
is $\Lambda/(2T)$; it cannot be identified directly with the integer
$n$. This is consistent with the factor-two and endpoint corrections
in the lensing paper's Eq.(90). Labels called $n$, $m$, $b$ or
$\epsilon$ in the cited papers must be translated locally: in this
repository $b=\kappa^{1/3}$ is a scale, not a radial-turning sign.

The 2017 near-extremal parameter equals our $b^2$, while its moving
near-ISCO source radius is scaled with that parameter. Our radii10
and30 stay fixed. The geometrically cancelled fold density and exact
finite endpoints must therefore be retained rather than obtained by
copying the asymptotic source-screen flux expression.

## Bounded manuscript claims after this comparison

The finite-methods manuscript may claim a precisely defined original
midpoint functional, complete finite event and physical-domain covers,
stationary-safe composition of a finite cap budget, explicit label and
boundary bookkeeping, and outward reproducible numerical certificates.
The analytic companion states an explicit uniform geometric coefficient
and original-functional remainder for the declared critical family.
It does not claim discovery of the critical inclination, near-extremal
radial scaling, photon-ring exponential accumulation or Kerr elliptic
solutions.

The comparison identifies the relevant prior results and differences
of scope. It does not prove that no other publication contains an
equivalent functional or quantitative theorem. Independent literature
review and mathematical assessment remain part of submission preparation;
they are not represented as already received external reports.
