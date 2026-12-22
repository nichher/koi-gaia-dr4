#!/usr/bin/env python3
"""Dynamical test. Usage: python3 -I stability.py PUBLICDIR NBODY_EXE [KOI ...]   -> data/stability.csv (one row per KOI; existing rows kept)
200 test planets per star, 1000 binary periods. Seed = 7 + int(100*KOI). See README for the set-up."""
import csv, math, os, subprocess, sys
import numpy as np
D, EXE = sys.argv[1:3]; want = set(sys.argv[3:]); fo = D + '/data/stability.csv'; nd = 200; n = 4000
aS = lambda mu, e: .464 - .380*mu - .631*e + .586*mu*e + .150*e*e - .198*mu*e*e            # mu = perturber mass fraction
aP = lambda mu, e: 1.60 + 5.10*e - 2.22*e*e + 4.12*mu - 4.27*e*mu - 5.09*mu*mu + 4.61*e*e*mu*mu
done = {r['koi'] for r in csv.DictReader(open(fo))} if os.path.exists(fo) else set()
cols = 'koi Pmax_median Pmax_p97.5 Pmin_cb_p2.5 frac_draws_in_gap survivors_A survivors_B n_per_star'.split()
if not done: open(fo, 'w').write(','.join(cols) + '\n')
for r in csv.DictReader(open(D + '/data/inputs.csv')):
    k = r['koi']; F = lambda c: float(r[c])
    if k in done or (want and k not in want): continue
    rng = np.random.default_rng(7 + int(float(k) * 100)); post = np.load(f"{D}/data/fit/{r['gaia_dr4']}_post.npy")
    q = post[rng.integers(len(post), size=n)]; P, e = q[:, 0].astype(float), np.clip(q[:, 1].astype(float), 0, .95)
    m1 = rng.uniform(F('m1_lo'), F('m1_hi'), n); m2 = np.clip(np.minimum(rng.uniform(F('m2_lo'), F('m2_hi'), n), m1), .01, None)
    if r['P_used']: P, e = rng.normal(F('P_used'), F('P_used_err'), n), np.clip(rng.normal(F('e_used'), F('e_used_err'), n), 0, .95)
    if r['m_inner_lo']: m1 = m1 + rng.uniform(F('m_inner_lo'), F('m_inner_hi'), n); m2 = rng.uniform(F('m_outer_lo'), F('m_outer_hi'), n)
    M = m1 + m2; lim = lambda mh, mo: P * np.clip(aS(mo / M, e), 1e-4, None)**1.5 * np.sqrt(M / mh)
    PS = np.maximum(lim(m1, m2), lim(m2, m1)); PP = P * aP(np.minimum(m1, m2) / M, e)**1.5
    Pk = F('P_koi'); ib = math.radians(F('inc_used')); L = []
    for tag, mh, mo in (('A', m1, m2), ('B', m2, m1)):
        for i in range(nd):
            c = math.sin(ib) * math.cos(rng.uniform(0, 2 * math.pi))      # cos(mutual inclination) for an edge-on planet, random node
            L.append(f"{tag} {P[i]} {e[i]} {mh[i]} {mo[i]} {Pk} {c} {rng.uniform(0,6.283)} {rng.uniform(0,6.283)} {rng.uniform(0,6.283)} 0")
    out = subprocess.run([EXE, '1000'], input='\n'.join(L) + '\n', capture_output=True, text=True, check=True).stdout.split('\n')
    s = {t: sum(int(x.split()[1]) for x in out if x.startswith(t + ' ')) for t in 'AB'}
    row = [k, round(float(np.median(PS)), 2), round(float(np.percentile(PS, 97.5)), 2), round(float(np.percentile(PP, 2.5)), 1), float(np.mean((Pk > PS) & (Pk < PP))), s['A'], s['B'], nd]
    open(fo, 'a').write(','.join(map(str, row)) + '\n'); print(*row, flush=True)
