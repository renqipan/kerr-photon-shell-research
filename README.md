# Nonuniform Near-Extremal Limits of Kerr Photon Rings

This project studies the solid angle of returning rays of one exact polar order as a Kerr black hole approaches extremal spin, and asks what their travel times reveal about the source. The reference geometry uses a zero-angular-momentum observer at $R_o=30M$ and an emitting sphere at $R_s=10M$. The order $n$ counts polar turning points over both legs of the radial return. The equatorial disk extension uses an annulus of fixed inner and outer radii.

[Manuscript PDF](manuscript/kerr-photon-rings.pdf) · [LaTeX source](manuscript/main.tex) · [Reproduction package](reproducibility/kerr-prd-reproduction.zip) · [Research summary](research/project_summary.md)

## Main results

- **Solid-angle crossover near the critical viewing angle.** Let $\kappa=\sqrt{1-a_{\rm Kerr}^2/M^2}$. At fixed $s=n\kappa^{1/3}$, a cubic radial potential determines the width of a complete polar order. The two signs of the observer's polar momentum meet at a projection fold near $i_*\simeq47.06^\circ$. The fold changes the solid-angle scaling from $\kappa^{7/3}$ at fixed inclinations above $i_*$ to $\kappa^2$ within an $O(\kappa^{2/3})$ inclination layer.
- **Travel times at the moving subcritical edge.** The area is exponentially small, with the finite-spin spherical-orbit instability in the exponent. The rescaled signed screen height tends to a Gaussian. Directions at larger absolute height arrive earlier, with a quadratic time deficit on the fluctuation scale.
- **Source geometry and flash harmonics.** In the critical and moving subcritical regimes, a fixed mask preserves the leading normalized time law if it has positive limiting occupation and its boundary has zero source probability. A narrowing equatorial flash strip can retain Fourier modes of source longitude in the folded arrival phase. A fixed equatorial annulus adds a phase average over emission radii, with transmission weights for intervening disk crossings. [Research summary and derivations](research/project_summary.md)

## Numerical evidence

| Configuration | Result | Supporting data |
| --- | --- | --- |
| Critical source cap with $\kappa=10^{-3}$, $n=20$, $i=i_*$, and cap radius $0.4$ rad | The cap selects $[3.746353\%,4.031630\%]$ of the full one-order solid angle. The relative half-width is below $3.668\%$. | [Outward-rounded enclosure](research/stage44/results/cap_certificate.json) |
| Moving edge with $s=2$, $\tau_{\rm edge}=0.45$, and $n=2560,10240,40960$ | The full-area interval has relative half-width below $0.094\%$ at each of the three finite spins. | [Fixed-parameter enclosures](research/stage44/results/edge_certificate.json) · [Parameter-window enclosures](research/stage44/results/edge_window.json) |
| Simultaneous flashes from a strip and from equatorial annuli | Figure 5 and Table V compare the phase, magnitude, and occultation effects using complex harmonics from ray integrations. The data include sampling seeds and resolution checks. | [Strip data](research/stage43/results/strip.json) · [Annulus data](research/stage44/results/disk_refinement.json) |

The area and cap occupation bounds use outward-rounded interval arithmetic. The arrival-time distributions and finite-order complex harmonics use floating-point ray integrals with numerical resolution checks.

## Reproduction and manuscript build

The [standalone ZIP archive](reproducibility/kerr-prd-reproduction.zip) contains fixed inputs, dependencies, interval coverage records, saved complex coefficients, and reproduction scripts. Run these commands from the unpacked archive or the repository root.

~~~sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
~~~

`audit` checks the archived coverage and data, `edge` recomputes a representative moving-edge enclosure from Table IV, and `cap` recomputes the main cap integral and combines it with the tail bounds. The reproduction guide includes commands for all three spins, the parameter window, Figure 5, and Table V. [Reproduction guide](reproducibility/README.md) · [Archive checksums](reproducibility/SHA256SUMS)

The manuscript uses REVTeX 4.2 with the `aps, prd, preprint` options. The `manuscript/` directory contains the text, appendices, bibliography, and compiled PDF. The `research/` directory preserves derivations, scripts, and numerical results by research stage. The `reproducibility/` directory contains the entry points for checking the manuscript's certificates, figures, and tables. [Build instructions](manuscript/README.md) · [Research-stage index](research/project_summary.md)

## Next research milestone

The manuscript revisions, cap and moving-edge certificate replays from the unpacked archive, and strip and annulus harmonic comparisons are complete. The next milestone is to submit the revised manuscript with its commit-pinned reproduction link. A subsequent physics study can add emitter motion, frequency shifts, and radiative transfer to test which geometric harmonics survive in flux and interferometric visibilities. [Reproduction methods](reproducibility/methods.md)
