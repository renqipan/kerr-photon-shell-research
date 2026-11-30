# Kerr photon rings reproduction package

This package reproduces the critical-cap calculation, the moving-subcritical area enclosures, and the complex arrival-phase harmonics reported in the [manuscript](https://github.com/renqipan/kerr-photon-shell-research/tree/main/manuscript). The [methods and numerical guarantees](methods.md) explain the arithmetic, coverage records, and scope of the replays.

## Download and run

Download the [version 1.1 ZIP](https://github.com/renqipan/kerr-photon-shell-research/archive/refs/heads/reproducibility-v1.1.zip), extract it, and open its top-level directory, which contains `manifest.json`. The manuscript's Data availability statement identifies the exact snapshot commit. Every replay verifies the SHA-256 hashes recorded in the manifest. If you are working in a full checkout of the research repository, you can run the commands from the repository root. For a deterministic ZIP and its checksum from that checkout, run `python3.12 reproducibility/bundle.py` and then `(cd reproducibility && sha256sum kerr-prd-reproduction.zip)`.

The reference environment is Linux x86-64 with Python 3.12.14.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r reproducibility/requirements.txt
.venv/bin/python reproducibility/replay.py audit
.venv/bin/python reproducibility/replay.py edge
.venv/bin/python reproducibility/replay.py cap
```

- `audit` checks archived coverage and inequalities, recomputes the outward strip-tail bound, and exports the complex coefficients and figures.
- `edge` recomputes the full-band point enclosure for $n=2560$ in Table IV by default.
- `cap` recomputes the mixed-precision direct integral on $0\leq Z\leq8$ for both signs and combines it with the archived outer bounds. The direct classifier uses binary64 with explicit margins in addition to Arb. It saves completed strips and resumes when run again with the same output directory.

## Full numerical replays

```sh
.venv/bin/python reproducibility/replay.py edge --all-spins --window
.venv/bin/python reproducibility/replay.py harmonics
```

The first command covers all three spins and the parameter window in Table IV. The second reruns the Sobol samples for Fig. 5 and Table V and exports unrounded real and imaginary parts, with seeds and integration and precision diagnostics. Output goes to `replay-output/` by default. Use `--output DIR` to change the directory and `--workers N` to set the number of worker processes for the replays. Run Python with assertions enabled.

## Archived inputs and outputs

| Contents | Files |
| --- | --- |
| Fixed inputs and software versions | [Settings](settings.json) · [Dependencies](requirements.txt) |
| Critical cap and moving-edge areas | [Mixed-precision cap result](../research/stage44/results/cap_certificate.json) · [Moving-edge point enclosures](../research/stage44/results/edge_certificate.json) · [Parameter-window enclosures](../research/stage44/results/edge_window.json) |
| Figure 5 complex harmonics and truncation | [Coefficients and refinement diagnostics](../research/stage43/results/strip.json) · [Outward strip-tail bound](../research/stage43/results/strip_tail.json) |
| Table V annulus harmonics | [High-resolution results](../research/stage44/results/disk_refinement.json) · [Lower-resolution comparison](../research/stage44/results/disk.json) |

[Version 1.0 and its ZIP checksum](https://github.com/renqipan/kerr-photon-shell-research/tree/1e221e990694934a160f0c0d85ed2b7329120239/reproducibility)
