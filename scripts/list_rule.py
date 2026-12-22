#!/usr/bin/env python3
"""Final list. Usage: python3 -I list_rule.py REPODIR. Every usable-orbit candidate between the nominal limits is put through the two conditions:
(1) P_koi between the circumstellar and circumbinary limits in all 4000 draws; (2) at most 5% of the 200 integrated planets survive around either star.
Two KOIs are set aside by hand, for the reasons printed. Also prints the range of thresholds in (2) that gives the same list."""
import csv, sys
D = sys.argv[1]; rd = lambda f: list(csv.DictReader(open(f'{D}/data/{f}')))
HAND = {'6542.01': 'P_koi is one third of the binary period to 4 parts in 10^5: a harmonic', '7281.01': 'P_koi > P_b; the host is a triple and the planet could orbit the outer star'}
S = {r['koi']: r for r in rd('stability.csv')}
C = [r['koi'][1:].lstrip('0') for r in rd('selection_candidates.csv') if r['zone'].startswith('forb')]; ok = []; f1 = {}
for k in C:
    if k in HAND: print(k, 'set aside:', HAND[k]); continue
    s = S[k]; g = float(s['frac_draws_in_gap']); x = max(int(s['survivors_A']), int(s['survivors_B'])) / int(s['n_per_star']); f1[k] = (g, x)
    if g == 1 and x <= .05: ok.append(k)
    else: print(k, f'not listed: in the gap in {g:.4f} of draws, survivors {x:.3f}')
inp = [r['koi'] for r in rd('inputs.csv') if r['listed'] == '1']
print(len(C), 'between the nominal limits;', len(ok), 'listed'); print('same as inputs.csv listed flag:', sorted(ok) == sorted(inp))
lo = max(f1[k][1] for k in ok); rej = sorted(v[1] for k, v in f1.items() if k not in ok); print(f'largest listed fraction {lo:.3f}; rejected fractions {rej}; condition 2 alone gives the same list for thresholds from {lo:.3f} up to just under {rej[0]:.3f}')
