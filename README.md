# Kepler candidates in the unstable period range of Gaia DR4 binaries

NASA's cumulative KOI table still lists these 19 Kepler signals as planet candidates. Gaia DR4 shows that each host is a binary star, and that the candidate's period falls where a planet should not last: too long to stay with one star, too short to circle both. If the Gaia orbits are right, these signals are unlikely to be planets of either star in the binary.

**What this does not show.** A transit on a third, unrelated or outer star is not excluded. Planets on eccentric orbits were not tested. No confirmed Kepler planet has a host with a usable Gaia orbit, so there is no positive control. Eight of the 19 had already been rejected or set aside by Lissauer et al. (2024).

**The list:** [`results.csv`](results.csv), 19 KOIs, one row each.

Status: 2026-12-22, not submitted and not peer reviewed. By Nicholas Hernandez. Code and text were produced with Claude (Anthropic) under the author's direction, and no professional astronomer has reviewed them. Corrections are welcome: please open an issue.

## Related work
- Wang et al. (2015, ApJ 815, 127) made the same argument for one object, KOI-1168.01.
- Tarrants & Mendes (2023, arXiv:2310.12380), C. Ake (doi:10.5281/zenodo.25263725) and D. Chini (github.com/dougchini/kepler-koi-gaia-dr4) use Gaia binaries with the *same* period as the candidate to find eclipsing binaries.
- Stability limits: Holman & Wiegert (1999, AJ 117, 621).

## Reproduce
Needs Python 3 with NumPy and SciPy, and gcc. Run from this folder.

```
gcc -O3 -march=native -ffast-math -fno-finite-math-only -o nbody scripts/nbody.c -lm
bash scripts/fetch_epoch.sh data/ids.txt data/epoch     # Gaia DR4 epoch data (copies are included)
python3 -I scripts/epoch_fit.py .                       # orbit fits -> data/fit (skips existing)
python3 -I scripts/rvtest.py .                          # velocity test -> data/rvtest.csv
python3 -I scripts/rv_special.py .                      # KOI-7938 and KOI-6108 -> data/rv_special.csv
python3 -I scripts/stability.py . ./nbody               # limits and integrations -> data/stability.csv (skips existing)
python3 -I scripts/make_table.py .                      # results.csv, table.tex, numbers quoted in the note
```

`epoch_fit.py` and `stability.py` skip rows that already exist. Delete `data/fit` or `data/stability.csv` to recompute them.

## Method details
- **Orbit fits:** AF CCD measurements used by AGIS are averaged per transit; blended or multi-peak transits are dropped. A grid over period (15-8000 d), eccentricity and phase solves nine linear terms at each point. The best 25 minima are refined. Up to three transits beyond 5 sigma are clipped. Errors are scaled up if the reduced chi-squared exceeds 1. The posterior is a Metropolis chain in ln P, e and phase.
- **Seeds:** Gaia source ID modulo 2^32 (fits), 3 (permutations), 7 + int(100 x KOI number) (stability).
- **Masses:** uniform over the union of the Gaia DR4 `nss_masses`, Gaia FLAME and Kepler DR25 ranges, with M_B <= M_A.
- **KOI-6108:** the inner 9.38 d pair is one body. The inner companion (0.35-0.80 Msun) and outer star (0.10-1.50 Msun) ranges are my choice.
- **Integrator:** restricted three-body, Dormand-Prince 5(4), adaptive step, relative tolerance 1e-8, first step P/60. The planet's semimajor axis uses the mass of its host alone. A planet counts as surviving if it stays within 2 a_b (1 + e_b) of its host and never comes within 0.01 au of either star. It is not checked for still transiting at the KOI period.
- **Check of the integrator:** `data/validation_*.txt`, five binaries at 0.7-2.0 times the Holman & Wiegert (1999) critical distance, 300 binary periods.
- **Upper limits:** one-sided 95% Clopper-Pearson.

## Data and access dates
- NASA Exoplanet Archive cumulative KOI table: 2026-12-19.
- Gaia DR4 tables (`nss_two_body_orbit`, `nss_two_body_orbit_supp`, `nss_masses`) and epoch data: 2026-12-19 to 2026-12-22. Credit: ESA/Gaia/DPAC.
- Lissauer et al. (2024), PSJ 5, 152, Table 1.

## Not reproducible from this folder alone
`scripts/select_orbits.py` made `data/selection_candidates.csv`. It needs the full KOI table and the DR4 rows for 8198 hosts, which are not included.
`own_dof` counts transits minus 12. `gof_F2` is the DR4 goodness of fit and is not on the same scale as `own_chi2`.

## Licence
Code, text and derived tables: MIT (see `LICENSE`). The files in `data/epoch` are Gaia DR4 data: credit ESA/Gaia/DPAC and follow the Gaia archive terms.
