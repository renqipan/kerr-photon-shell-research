# Reproduction of the referee-revision calculations

The validation archive is for author review. It contains a selected set of programs, scene inputs, results, and figure data. Paths below are relative to the unpacked root. Python 3.12 and the versions in the requirements file were used for the replays.

    python -m pip install -r research/stage43/requirements.txt
    python research/stage43/audit.py --output audit-replay.json
    python research/stage43/crossover.py --workers 2 --output crossover-replay.json
    python research/stage43/dynamics.py timing --workers 2 --output timing-replay.json
    python research/stage43/dynamics.py strip --workers 2 --output strip-replay.json
    python research/stage43/precision.py
    python research/stage43/figures.py --output figure-replay

The JSON files give scene parameters, actual scaled order, resolution, and model predictions. The timing file gives the common CDF grid and weighted screen quantiles. The strip file gives all radial strata and both signs, real and imaginary coefficients, sampling seeds, radial-rule checks and terminal residuals. The figure exporter renders the archived results. To plot a fresh replay, place the corresponding replay files under the original names in a copy of the archive.

## Earlier finite-area checks

The original 36 scenes, including inputs and all levels of ray refinement, are in [geometry.json](../stage34/results/geometry.json). The solver scans the log width over the stated outward tube, locates each detected phase crossing, and integrates the resulting width intervals. Its reproduction entry point accepts the number of worker processes.

    python research/stage34/reproduce.py --only geometry --workers 2

The ordinary solver uses a log-width floor $10^{-230}$. It records the number of scans that reach the floor and the number of sampled nonmonotone intervals. For the much smaller moving-edge widths, the Stage 43 method keeps logarithmic area and evaluates the positive outer-root quotient in a logarithmic radial coordinate. Angular factors evaluated at the spherical label differ only by the tiny width perturbation on these particular scenes. The fixed-ray comparisons give resolution and root diagnostics. The area and sweep numerics are floating computations. The outward enclosures are supplied separately for the stated benchmark parameters.

## Interval evidence

The critical geometry recombination reads the saved main-chart lower and upper integrals, the additional-branch exclusion budget, and the complement width bound. The source fraction uses the tighter complement geometry budget together with the saved direct-strip and azimuth bounds. In a complete project checkout, the following command also verifies all saved case-17 phase exclusions and sums the raw event and tail cells.

    python research/stage43/audit.py --raw --output raw-audit-replay.json

The compact archive includes the inputs to the summary recombination. The high-volume case-17 cells and the original inputs for the historical cap strip assembly are in the project archive. With those inputs, the source bound is reassembled by running the calculation in Stage 28. Compare printed outward endpoints when library serialization differs in the final digits. Recomputing the older cell enclosures from scratch uses the Stage 11 and 28 programs and is substantially more expensive than replaying their saved bounds.

The moving-edge outward calculation regenerates its finite ball integrals from the analytic inputs and the radial/period guard constants. The optional window recomputes all 32 parameter cells. The strip tail program gives an absolute area bound outside the newer numerical strip cut at the same certified scene.

    python research/stage39/certificate.py --depth 2048 --window --output edge-certificate-replay.json
    python research/stage43/strip_tail.py --output strip-tail-replay.json

The edge JSON includes the interpolation tube, clock and inverse bin multipliers, near core, positive near tail, and far area charge. The critical and moving-edge interval checks enclose geometry; the numerical CDFs and complex harmonic comparisons use independent ray and sampling refinements.
