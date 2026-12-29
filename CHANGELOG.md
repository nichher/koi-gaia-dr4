# Changelog

## 1.2.0 (2026-12-29)
The list of 19, the data and the code are unchanged.

### Added
- `paper/`: the paper as PDF and LaTeX source. It has been in the repository since 22 December, but was added after 1.1.0 was archived. This release puts it in the Zenodo record.

## 1.1.0 (2026-12-22)
The list of 19 is unchanged. A full rerun gave identical orbit fits, limits, survivor counts and velocity tests on the same machine.

### Corrected
- `nbody.c`: the header named an integrator that was never used (DOP853/RKF7(8)). It is Dormand-Prince 5(4). No code changed.
- `select_orbits.py`, `rv_special.py`: docstrings named the wrong scripts.
- README: the integrator check loses most planets beyond 1.0-1.6 times the Holman & Wiegert distance. The first note said "within 30%", which fails for the e = 0.6 test binary.
- README: says that 4000 draws set the limits and only the first 200 or 1000 are integrated.
- README: says that survivor counts change slightly with compiler or CPU, because the orbits are chaotic.

### Added
- `data/selection/`: inputs that let `select_orbits.py` run from this folder. It reproduces `selection_candidates.csv` exactly.
- `scripts/list_rule.py`: applies the listing rule, which was a manual step before, and prints the range of thresholds that gives the same list (2.0% to just under 18.5% for the first run).
- `data/inputs.csv`: KOI-5262.01 and KOI-5925.01 (tested, not listed) and a `listed` column. `data/stability.csv`, `data/fit/` and `data/epoch/`: their results and data. `rvtest.py` now tests listed KOIs only, as before in effect.
- `scripts/robust.py`, `scripts/nbody2.c`, `robustness/` (plan), `data/robust_runs.csv`: 1000 planets per star, 100 to 3000 binary periods, eccentric starts, tilted binaries, tighter tolerance.
- `scripts/rv_uniform.py`, `data/rv_uniform.csv`: both permutation schemes on every system. The same ten pass.
- `results.csv`: columns for the 1000-planet run. `table.tex` now shows those counts.

## 1.0 (2026-12-22)
First public version.
