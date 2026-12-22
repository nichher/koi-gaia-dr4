# Robustness plan. Frozen 2026-12-22T10:12:27Z, before any of these runs.
Known when written: published counts (at most 4 of 200), and the audit reading of the code. Not known: any result below.
Targets: the 19 listed KOIs, plus three unlisted ones as contrast (5262.01, 5925.01, 6216.01).
Failure rule (same 5% as the note): a listed KOI is dropped if, in any run of 1000 binary periods or longer, more than 5% of planets survive around either star.
If a 200-planet run gives more than 5% and at most 10%, it is repeated once with 1000 planets and a new seed, and the repeat decides. Nothing else may be changed.
A. Duration: the published 200 planets per star (same seeds), run to 3000 P_b; survivors at 100, 300, 1000, 3000. Runs of 100 and 300 are information only.
B. 1000 planets per star, 1000 P_b, seed 20261222 + int(100*KOI), for all targets (needed where any survived: 5176, 5389, 6216.02, 7750).
C. Eccentric start: e_p = 0.2, 0.4, 0.6 (three runs), 200 planets per star, 1000 P_b, random argument of periastron and mean anomaly, seed 31000000*(10 e_p) + int(100*KOI). Period still sets the semimajor axis with the host mass alone.
D. Binary inclination: as B's set-up with 200 planets, but the inclination moved 2 catalogue errors toward 90 deg (the direction that allows a flatter retrograde orbit). Seed 77000000 + int(100*KOI). All targets.
E. Integrator: published planets for 5176, 5389, 6216.02, 7750 with tolerance 1e-10 instead of 1e-8. Information only, but counts must not cross 5%.
F. Threshold: from the published runs and from B, the range of survival thresholds giving the same list among all targets that meet the period condition.
Code: robust/robust.py, robust/nbody2.c (adds e_p, omega_p, tolerance; must reproduce nbody.c exactly for e_p = 0, tol 1e-8).
