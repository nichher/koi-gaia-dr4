# Kepler candidates in the unstable period range of Gaia DR4 binaries

[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25536101-blue)](https://doi.org/10.5281/zenodo.25536101)

The DOI above covers all versions and leads to the latest. Version 1.2.0 (with the paper): [10.5281/zenodo.25761615](https://doi.org/10.5281/zenodo.25761615). Version 1.1.0 (list, data and code, the same as in 1.2.0): [10.5281/zenodo.25536102](https://doi.org/10.5281/zenodo.25536102).

NASA's cumulative KOI table still lists these 19 Kepler signals as planet candidates. Gaia DR4 shows that each host is a binary star, and that the candidate's period falls where a planet should not last: too long to stay with one star, too short to circle both. If the Gaia orbits are right, these signals are unlikely to be planets of either star in the binary.

**What this does not show.** The result depends on the Gaia orbits being right and complete. Even then a signal could be a transit on a third star or a false alarm, and this work does not say which. Planets starting on circular orbits and at eccentricities 0.2, 0.4 and 0.6 were tested, nothing else. No confirmed Kepler planet has a host with a usable Gaia orbit, so there is no positive control. Eight of the 19 had already been rejected or set aside by Lissauer et al. (2024).

**The paper:** [Nineteen Kepler Planet Candidates in the Dynamically Unstable Period Range of Gaia DR4 Binaries](paper/Nineteen_Kepler_candidates_Gaia_DR4_binaries.pdf) (PDF, 3 pages; [LaTeX source](paper/paper.tex)).

**The list:** [`results.csv`](results.csv), 19 KOIs, one row each.

Status: 2026-12-23, published here only, not peer reviewed. By Nicholas Hernandez. Code and text were produced with Claude (Anthropic) under the author's direction, and no professional astronomer has reviewed them. Corrections are welcome: please open an issue.

## Related work
- Wang et al. (2015, ApJ 815, 127) made the same argument for one object, KOI-1168.01.
- Tarrants & Mendes (2023, arXiv:2310.12380), C. Ake (doi:10.5281/zenodo.25263725) and D. Chini (github.com/dougchini/kepler-koi-gaia-dr4) use Gaia binaries with the *same* period as the candidate to find eclipsing binaries.
- Stability limits: Holman & Wiegert (1999, AJ 117, 621).

## Reproduce
Needs Python 3 with NumPy and SciPy, and gcc. Run from this folder.

```
gcc -O3 -march=native -ffast-math -fno-finite-math-only -o nbody scripts/nbody.c -lm
bash scripts/fetch_epoch.sh data/ids.txt data/epoch     # Gaia DR4 epoch data (copies are included)
python3 -I scripts/select_orbits.py .                   # all KOIs with a DR4 orbit -> data/selection_all.csv, selection_candidates.csv
python3 -I scripts/epoch_fit.py .                       # orbit fits -> data/fit (skips existing)
python3 -I scripts/rvtest.py .                          # velocity test -> data/rvtest.csv
python3 -I scripts/rv_special.py .                      # KOI-7938 and KOI-6108 -> data/rv_special.csv
python3 -I scripts/stability.py . ./nbody               # limits and integrations -> data/stability.csv (skips existing)
python3 -I scripts/list_rule.py .                       # applies the two listing conditions, prints the threshold range
gcc -O3 -march=native -ffast-math -fno-finite-math-only -o nbody2 scripts/nbody2.c -lm
python3 -I scripts/robust.py . ./nbody2 data/robust_runs.csv B     # 1000 planets per star; other runs: A C2 C4 C6 D E
python3 -I scripts/rv_uniform.py .                      # both permutation schemes on every system -> data/rv_uniform.csv
python3 -I scripts/make_table.py .                      # results.csv, table.tex, numbers quoted in the note
```

`epoch_fit.py` and `stability.py` skip rows that already exist. Delete `data/fit` or `data/stability.csv` to recompute them.

## How the samples relate
1. For each system, 4000 binaries are drawn: period and eccentricity from the orbit fit, masses from flat ranges, inclination fixed at the fitted value.
2. All 4000 set the analytic limits and the first listing condition (`Pmax`, `Pmin`, `frac_draws_in_gap`).
3. Only the first 200 (`stability.py`) or first 1000 (`robust.py`, run B) are integrated. The same binaries are used for star A and star B, with a new random node, planet phase, binary phase and apsidal angle for each planet.
4. The analytic limits assume a coplanar prograde planet. The integrations use random orientations of an edge-on planet orbit, so half are retrograde.

## Listing rule
`list_rule.py` lists a candidate if its period is between the limits in all 4000 draws and at most 5% of planets survive around either star. The 5% was chosen after the first runs. KOI-6542.01 and KOI-7281.01 are set aside by hand; the script prints why.

## Method details
- **Orbit fits:** AF CCD measurements used by AGIS are averaged per transit; blended or multi-peak transits are dropped. A grid over period (15-8000 d), eccentricity and phase solves nine linear terms at each point. The best 25 minima are refined. Up to three transits beyond 5 sigma are clipped. Errors are scaled up if the reduced chi-squared exceeds 1. The posterior is a Metropolis chain in ln P, e and phase.
- **Seeds:** Gaia source ID modulo 2^32 (fits), 3 (permutations), 7 + int(100 x KOI number) (stability).
- **Masses:** uniform over the union of the Gaia DR4 `nss_masses`, Gaia FLAME and Kepler DR25 ranges, with M_B <= M_A.
- **KOI-6108:** the inner 9.38 d pair is one body. The inner companion (0.35-0.80 Msun) and outer star (0.10-1.50 Msun) ranges are my choice.
- **Velocity test:** weighted fit of a mean and one signed amplitude; the statistic is the drop in chi-squared. `rvtest.py` shuffles (velocity, error) pairs. `rv_special.py` (KOI-7938, KOI-6108) shuffles normalised residuals. `rv_uniform.py` runs both schemes on every system and gives the same ten detections.
- **Not used as evidence:** `rvs_two_body_orbit`. Its period, eccentricity and angles come from a preliminary astrometric run (Bashi et al. 2026, A&A, doi:10.1051/0004-6361/202662769).
- **Integrator:** restricted three-body, binary on a fixed Kepler orbit, Dormand-Prince 5(4), adaptive step, relative tolerance 1e-8, first step P/60. The planet's semimajor axis uses the mass of its host alone. A planet counts as surviving if it stays within 2 a_b (1 + e_b) of its host and never comes within 0.01 au of either star. It is not checked for still transiting at the KOI period.
- **Check of the integrator:** `data/validation_*.txt`, five binaries at 0.7-2.0 times the Holman & Wiegert (1999) critical distance, 300 binary periods, four planets each. Most planets are lost beyond 1.0-1.6 times that distance (1.6 for the e = 0.6 binary).
- **Repeatability:** these orbits are chaotic, so another compiler or CPU changes which planets survive. Expect the counts to move by a few planets. The fits, limits and p-values repeat exactly.
- **Upper limits:** one-sided 95% Clopper-Pearson.

## Data and access dates
- NASA Exoplanet Archive cumulative KOI table: 2026-12-19.
- Gaia DR4 tables (`nss_two_body_orbit`, `nss_two_body_orbit_supp`, `nss_masses`) and epoch data: 2026-12-19 to 2026-12-22. Credit: ESA/Gaia/DPAC.
- Lissauer et al. (2024), PSJ 5, 152, Table 1.

## Selection inputs
`data/selection/` holds the KOI table (the nine columns used), the KOI host to Gaia DR4 source match, and the DR4 rows for those hosts, so `select_orbits.py` runs from this folder. The match itself (DR4 sources within 3 arcsec of the KIC position, taking the smallest sum of separation in arcsec and |G - Kp| in mag; 8198 of 8214 hosts) and the mass ranges in `inputs.csv` were made earlier and are given as data.
`own_dof` counts transits minus 12. `gof_F2` is the DR4 goodness of fit and is not on the same scale as `own_chi2`.

## Licence
Code, text and derived tables: MIT (see `LICENSE`). The files in `data/epoch` are Gaia DR4 data: credit ESA/Gaia/DPAC and follow the Gaia archive terms.
