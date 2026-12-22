#!/usr/bin/env python3
"""Robustness runs for the listed KOIs (plan: robustness/PLAN.md). Usage: python3 -I robust.py REPODIR NBODY2_EXE OUT.csv RUN [KOI ...]
RUN is A, B, C2, C4, C6, D, E or R:<run>:<seed> (repeat of <run> with 1000 planets). Rows that exist are kept."""
import csv, math, os, subprocess, sys
import numpy as np
D, EXE, OUT, RUN = sys.argv[1:5]; want = set(sys.argv[5:]); n = 4000
base = RUN.split(':')[1] if RUN[0] == 'R' else RUN
inc_err = {r['koi']: float(r['inc_err']) for r in csv.DictReader(open(D + '/data/inclination_errors.csv'))}
def draws(r, rng):          # same order of random numbers as stability.py
    F = lambda c: float(r[c]); post = np.load(f"{D}/data/fit/{r['gaia_dr4']}_post.npy")
    q = post[rng.integers(len(post), size=n)]; P, e = q[:, 0].astype(float), np.clip(q[:, 1].astype(float), 0, .95)
    m1 = rng.uniform(F('m1_lo'), F('m1_hi'), n); m2 = np.clip(np.minimum(rng.uniform(F('m2_lo'), F('m2_hi'), n), m1), .01, None)
    if r['P_used']: P, e = rng.normal(F('P_used'), F('P_used_err'), n), np.clip(rng.normal(F('e_used'), F('e_used_err'), n), 0, .95)
    if r['m_inner_lo']: m1 = m1 + rng.uniform(F('m_inner_lo'), F('m_inner_hi'), n); m2 = rng.uniform(F('m_outer_lo'), F('m_outer_hi'), n)
    return P, e, m1, m2
cols = 'run,koi,star,n,n_periods,ep,inc,seed,tol,s100,s300,s1000,s3000'.split(',')
if not os.path.exists(OUT): open(OUT, 'w').write(','.join(cols) + '\n')
done = {(r['run'], r['koi']) for r in csv.DictReader(open(OUT))}
for r in csv.DictReader(open(D + '/data/inputs.csv')):
    k = r['koi']; k100 = int(float(k) * 100)
    if (RUN, k) in done or (want and k not in want): continue
    ep = {'C2': .2, 'C4': .4, 'C6': .6}.get(base, 0.); nd = 1000 if base == 'B' or RUN[0] == 'R' else 200; N = 3000 if base == 'A' else 1000; tol = 1e-10 if base == 'E' else 1e-8
    seed = int(RUN.split(':')[2]) + k100 if RUN[0] == 'R' else 7 + k100 if base in 'AE' else 20261222 + k100 if base == 'B' else 77000000 + k100 if base == 'D' else 31000000 * round(10 * ep) + k100
    inc = float(r['inc_used'])
    if base == 'D': s = 2 * inc_err[k]; inc = 90. if abs(inc - 90) <= s else inc + math.copysign(s, 90 - inc)
    rng = np.random.default_rng(seed); P, e, m1, m2 = draws(r, rng); ib = math.radians(inc); L = []
    for tag, mh, mo in (('A', m1, m2), ('B', m2, m1)):
        for i in range(nd):
            c = math.sin(ib) * math.cos(rng.uniform(0, 2 * math.pi)); a = [rng.uniform(0, 6.283) for _ in range(3)]
            L.append(f"{tag} {P[i]} {e[i]} {mh[i]} {mo[i]} {r['P_koi']} {c} {a[0]} {a[1]} {a[2]} 0 {ep} {rng.uniform(0, 6.283) if ep else 0}")
    out = [x.split() for x in subprocess.run([EXE, str(N), str(tol)], input='\n'.join(L) + '\n', capture_output=True, text=True, check=True).stdout.splitlines()]
    assert len(out) == 2 * nd
    for t in 'AB':
        T = [float('inf') if x[1] == '1' else float(x[2]) for x in out if x[0] == t]; S = [sum(q > lim for q in T) for lim in (100, 300, 1000, 3000)]
        if N < 3000: S[3] = ''
        row = [RUN, k, t, nd, N, ep, round(inc, 2), seed, tol] + S; open(OUT, 'a').write(','.join(map(str, row)) + '\n'); print(*row, flush=True)
