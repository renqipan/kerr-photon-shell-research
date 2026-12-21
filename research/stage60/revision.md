# Solid angles and arrival times of high-order Kerr photon rings near extremality

The [single-column article](../../manuscript/kerr-photon-rings.pdf) has 33 pages, five figures and two tables. The [Supplemental Material](../../manuscript/kerr-photon-rings-supplement.pdf) has 43 pages, two figures and five tables. The [version 1.4 archive](https://github.com/renqipan/kerr-photon-shell-research/tree/130b94d42f97f2318cb773bfda92bca8a5651119/reproducibility) contains the numerical inputs and [replay instructions](../../reproducibility/README.md).

## Observables

Figure 1 moves the return geometry into the article. The four polar turns and three equator crossings in the example select different bins. At a recentered time cutoff the leading late fraction for a fixed equator-crossing count has $1/\sqrt{2}$ times the polar-turn coefficient. The finite-order probability bounds use polar turns, both polar signs and the full bin in $0<w\leq0.01$ on the unmasked observer sky. Table I states the inclination domains.

## Numerical comparisons

- [Area](controls.json). For $i=60^\circ$, $\kappa=10^{-7}$ and $n=431$, the November fixed-spin comparison gave $+16.41\%$ using 220 nodes in $x$. At the same ray denominator the logarithmic chart gives $+8.88\%$ at 220, 440, 880 and 1760 nodes. Table S1 retains this correction.
- [Time](timing.json). Figure 3(c) tests two cutoffs. Equation (H22) and Table S4 give the separate uniform bound. Recombining the 302 intervals gives upward bounds of $0.87643002$ and $0.88464713$ on the signed and positive error coefficients. The bounds in Eq. (50) are unchanged.
- [Source cap](cap.json). Figure 4 pairs the fractional and absolute areas. At $n=20$, going from $\nu=-14$ to $-8$ increases the cap area by a factor in $[42.42641,43.79758]$. The full order grows faster. Its occupied fraction falls by $0.18276$–$0.30147$ percentage points. The rotated-center means are numerical controls.
- [Disk](disk.json). Table II compares the normalized and absolute harmonics. Equation (74) gives the adjacent physical phase slopes and Table S5 the mode bounds. Figure 5 separates the three enclosed orders from the five sampled orders. Both fitted exponents after quadratic subtraction remain above the finite-range $h_e$ slope of $0.333402$ by more than their marginal sampling half-widths.

## Verification

A clean audit verified 420 archive members and reproduced the seven figures after excluding PDF date metadata. Fresh calculations reproduced the 264-bit order intervals, the seven-threshold and twelve-ray checks and the three inner-annulus integrations with their oscillatory bounds. These tests reuse the geometric records. The sampling analysis uses archived moments. The complete raw sky grid and all Sobol realizations were not regenerated.

The [version 1.3 manuscript](https://github.com/renqipan/kerr-photon-shell-research/tree/7926044919e2f67fa2ad8bf5e673828f476c0541/manuscript) and [version 1.3 archive](https://github.com/renqipan/kerr-photon-shell-research/tree/43fe8f87131d703baadafd29b3c942d51ed4d008/reproducibility) retain the previous numbering and inputs.
