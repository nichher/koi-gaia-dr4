#!/usr/bin/env python3
"""Own orbit fits to Gaia DR4 epoch astrometry, and an independent test with RVS epoch velocities.
Usage: python3 -I epoch_fit.py REPODIR   (reads data/ids.txt, data/epoch; writes data/fit/<sid>.json, posterior .npy)
Astrometry model: 5 single-star terms + 4 Thiele-Innes terms (linear) on a grid in (P,e,phase), then simplex refinement.
Errors are scaled so the best orbit has reduced chi2 = 1 (only if > 1). Posterior: Metropolis in (lnP, e, phase) with linear terms profiled."""
import csv, json, math, os, sys
import numpy as np
from scipy.optimize import minimize
from scipy.stats import f as Fdist
csv.field_size_limit(10**7)
D = os.path.join(sys.argv[1], 'data'); O = os.path.join(D, 'fit'); os.makedirs(O, exist_ok=True)
T0 = 7.5 * 365.25   # J2017.5 in days from J2010.0
def arr(s): return np.array([float(x) if x.strip() not in ('', 'null') else np.nan for x in s.strip('()').split(',')])
def boo(s): return np.array([x.strip() == 'true' for x in s.strip('()').split(',')])
def kepler(M, e):
    M = np.mod(M + np.pi, 2 * np.pi) - np.pi
    E = M + 0.85 * e * np.sign(np.sin(M))
    for _ in range(12):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E
def load_ast(p):
    out = []
    for r in csv.DictReader(open(p)):
        y, s, u = arr(r['centroid_pos_al']), arr(r['centroid_pos_error_al']), boo(r['used_by_agis_al'])
        psi = arr(r['scan_pos_angle']); t = arr(r['obs_time_tcb'])
        g = u & np.isfinite(y) & np.isfinite(s) & (s > 0); g[0] = False
        if g.sum() < 3 or r['blended'] == 'true' or r['multipeak'] == 'true' or not r['parallax_factor_al']: continue
        med = np.median(y[g]); mad = 1.4826 * np.median(np.abs(y[g] - med)) + 1e-3
        g &= np.abs(y - med) < 5 * max(mad, np.median(s[g]))
        w = 1 / s[g]**2
        out.append((np.mean(t[g]) / 86400e9 + float(r['obs_time_bary_corr'] or 0) / 86400e9 - T0, np.sum(w * y[g]) / w.sum(),
                    w.sum()**-0.5, math.radians(np.mean(psi[g])), float(r['parallax_factor_al'])))
    return np.array(sorted(out)).T
class Ast:
    def __init__(s, d):
        s.t, s.y, s.s, psi, pf = d; s.sn, s.cs = np.sin(psi), np.cos(psi); yr = s.t / 365.25
        s.B = np.column_stack([s.sn, s.cs, yr * s.sn, yr * s.cs, pf]) / s.s[:, None]
        s.Q, _ = np.linalg.qr(s.B); s.z = s.y / s.s; s.r = s.z - s.Q @ (s.Q.T @ s.z); s.c5 = float(s.r @ s.r); s.n = len(s.t)
    def cols(s, P, e, ph):
        E = kepler(2 * np.pi * s.t / P - ph, e); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
        return np.stack([X * s.cs, X * s.sn, Y * s.cs, Y * s.sn], -1) / s.s[:, None]   # A,B,F,G
    def chi2(s, P, e, ph):
        if not (0 <= e < 0.97) or P < 5: return 1e12
        C = s.cols(P, e, ph); C = C - s.Q @ (s.Q.T @ C); q, _ = np.linalg.qr(C)
        return s.c5 - float(np.sum((q.T @ s.r)**2))
    def lin(s, P, e, ph):
        M = np.column_stack([s.B, s.cols(P, e, ph)]); x, *_ = np.linalg.lstsq(M, s.z, rcond=None); cov = np.linalg.inv(M.T @ M); return x, cov
def grid(a, fr, es=(0, .25, .5, .7, .85), nph=(1, 10, 14, 20, 28)):
    """returns best chi2 per frequency with its (e,ph)"""
    best = np.full(len(fr), 1e12); arg = np.zeros((len(fr), 2))
    for e, m in zip(es, nph):
        for ph in np.arange(m) * 2 * np.pi / m:
            E = kepler(2 * np.pi * np.outer(fr, a.t) - ph, e); X = np.cos(E) - e; Y = np.sqrt(1 - e * e) * np.sin(E)
            C = np.stack([X * a.cs, X * a.sn, Y * a.cs, Y * a.sn], -1) / a.s[None, :, None]
            C = C - np.einsum('ij,fjk->fik', a.Q, np.einsum('ji,fjk->fik', a.Q, C))
            G = np.einsum('fji,fjk->fik', C, C) + 1e-9 * np.eye(4); b = np.einsum('fji,j->fi', C, a.r)
            c = a.c5 - np.einsum('fi,fi->f', b, np.linalg.solve(G, b[..., None])[..., 0])
            m_ = c < best; best[m_] = c[m_]; arg[m_] = (e, ph)
    return best, arg
def refine(a, P, e, ph):
    f = lambda x: a.chi2(math.exp(x[0]), abs(x[1]), x[2])
    x = np.array([math.log(P), max(e, .05), ph])
    for st in (1, .2):
        r = minimize(f, x, method='Nelder-Mead', options=dict(initial_simplex=np.vstack([x, x + [min(.02, .1 * P / 2000) * st, 0, 0], x + [0, .1 * st * (1 if x[1] < .8 else -1), 0], x + [0, 0, .3 * st]]), xatol=1e-6, fatol=1e-4, maxiter=900)); x = r.x
    return r.fun, math.exp(x[0]), abs(x[1]), x[2] % (2 * np.pi)
def campbell(A, B, F, G):
    u = (A*A + B*B + F*F + G*G) / 2; v = A*G - B*F; a0 = math.sqrt(u + math.sqrt(max(u*u - v*v, 0)))
    wpO = math.atan2(B - F, A + G); wmO = math.atan2(-(B + F), A - G)
    w = (wpO + wmO) / 2; ci = v / a0**2
    return a0, math.degrees(math.acos(max(-1, min(1, ci)))), w      # omega modulo pi
def rvload(p):
    o = []
    for r in csv.DictReader(open(p)):
        if r['rv_validity_flag'] != 'true' or not r['radial_velocity']: continue
        o.append((float(r['obs_time_rv']) - T0, float(r['radial_velocity']), float(r['radial_velocity_error'])))
    o = np.array(sorted(o)).T if o else np.zeros((3, 0))
    if o.shape[1] > 5:
        for _ in range(3):
            m = np.median(o[1]); s = 1.4826 * np.median(np.abs(o[1] - m)); o = o[:, np.abs(o[1] - m) < np.maximum(5 * s, 5 * o[2])]
    return o
def rvcurve(t, P, e, ph, w):
    E = kepler(2 * np.pi * t / P - ph, e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); return np.cos(nu + w) + e * math.cos(w)
def wls(M, y, s):
    x, *_ = np.linalg.lstsq(M / s[:, None], y / s, rcond=None); c = float(np.sum(((y - M @ x) / s)**2)); return x, c, np.linalg.pinv((M / s[:, None]).T @ (M / s[:, None]))
def rv_periodogram(t, y, s, fr, es=(0, .3, .5, .7), nph=(1, 10, 16, 24)):
    best = np.full(len(fr), 1e12); arg = np.zeros((len(fr), 2)); w = 1 / s**2
    for e, m in zip(es, nph):
        for ph in np.arange(m) * 2 * np.pi / m:
            E = kepler(2 * np.pi * np.outer(fr, t) - ph, e); d = 1 - e * np.cos(E); c = (np.cos(E) - e) / d; sn = np.sqrt(1 - e*e) * np.sin(E) / d
            M = np.stack([np.ones_like(c), c, sn], -1); G = np.einsum('fji,j,fjk->fik', M, w, M) + 1e-9 * np.eye(3); b = np.einsum('fji,j->fi', M, w * y)
            q = np.sum(w * y * y) - np.einsum('fi,fi->f', b, np.linalg.solve(G, b[..., None])[..., 0]); k = q < best; best[k] = q[k]; arg[k] = (e, ph)
    return best, arg
for line in open(os.path.join(D, 'ids.txt')):
    sid, ks = line.split(); fo = os.path.join(O, sid + '.json')
    fa = os.path.join(D, 'epoch', f'EPOCH_ASTROMETRY_{sid}.csv'); fr_ = os.path.join(D, 'epoch', f'EPOCH_PARAMETERS_RVS_SINGLE_{sid}.csv')
    if os.path.exists(fo) or not (os.path.exists(fa) and os.path.exists(fr_)): continue
    rng = np.random.default_rng(int(sid) % 2**32)
    a = Ast(load_ast(fa)); T = a.t[-1] - a.t[0]
    fr = np.arange(1 / 8000, 1 / 15, 1 / (8 * T)); b, ar = grid(a, fr)
    # refine the 25 best separated minima
    cand = []; order = np.argsort(b); used = []
    for i in order:
        if all(abs(fr[i] - u) > 0.35 / T for u in used):
            used.append(fr[i]); cand.append(refine(a, 1 / fr[i], *ar[i]))
        if len(used) >= 25: break
    cand.sort(); c, P, e, ph = cand[0]
    # clip up to 3 outlier transits and refit
    x, _ = a.lin(P, e, ph); M = np.column_stack([a.B, a.cols(P, e, ph)]); res = a.z - M @ x; rs = 1.4826 * np.median(np.abs(res)); bad = np.abs(res) > 5 * max(rs, 1); nclip = int(bad.sum())
    if 0 < nclip <= 3:
        d = np.array(load_ast(fa))[:, ~bad]; a = Ast(d); cand = sorted(refine(a, *q[1:]) for q in cand); c, P, e, ph = cand[0]
    dof = a.n - 12; k2 = max(1, c / dof)
    alt = next((q for q in cand[1:] if abs(q[1] / P - 1) > .05), None)
    x, cov = a.lin(P, e, ph); a0, inc, w = campbell(*x[5:9])
    # jackknife over 10 contiguous blocks
    jk = []
    for j in range(10):
        m = np.ones(a.n, bool); m[int(j * a.n / 10):int((j + 1) * a.n / 10)] = False
        aj = Ast(np.array([a.t, a.y, a.s, np.arctan2(a.sn, a.cs), a.B[:, 4] * a.s])[:, m]); q = refine(aj, P, e, ph); jk.append((round(q[1], 1), round(q[2], 3)))
    # posterior
    cur = np.array([math.log(P), e, ph]); lc = -c / k2 / 2; ch = []; step = np.array([.3 * 1 / max(5, a0 / 0.05) * P / T * .3, .02, .05]); S = None; acc = 0; nst = 24000
    for i in range(nst):
        if i in (3000, 6000, 9000) and acc > 30: S = np.linalg.cholesky(np.cov(np.array(ch[-2500:]).T) * 1.9 + 1e-12 * np.eye(3))
        pr = cur + (S @ rng.standard_normal(3) if S is not None else step * rng.standard_normal(3) * .5)
        if 0 <= pr[1] < .97 and math.log(20) < pr[0] < math.log(20000):
            l = -a.chi2(math.exp(pr[0]), pr[1], pr[2]) / k2 / 2
            if math.log(rng.random()) < l - lc: cur, lc = pr, l; acc += 1
        ch.append(cur.copy())
    ch = np.array(ch[9000:]); np.save(os.path.join(O, sid + '_post.npy'), np.column_stack([np.exp(ch[:, 0]), ch[:, 1]])[::5].astype('f4'))
    sig = a0 / math.sqrt(max(np.trace(cov[5:, 5:]) * k2 / 2, 1e-12))
    # scan-angle null model: harmonics 3 and 5 (+1..4) of scan angle instead of an orbit, same number of terms or more
    psi = np.arctan2(a.sn, a.cs); H = np.column_stack([a.B] + [g(m * psi) / a.s for m in (2, 3, 4, 5) for g in (np.sin, np.cos)]); xh, *_ = np.linalg.lstsq(H, a.z, rcond=None); csc = float(np.sum((a.z - H @ xh)**2))
    R = dict(sid=sid, koi=ks, n=a.n, T=round(T, 1), nclip=nclip, chi2_5=round(a.c5, 1), chi2=round(c, 1), dof=dof, P=round(P, 3), e=round(e, 4), a0=round(a0, 4), inc=round(inc, 1), plx=round(float(x[4]), 4), sig=round(sig, 1),
             P16=float(np.exp(np.percentile(ch[:, 0], 16))), P84=float(np.exp(np.percentile(ch[:, 0], 84))), P2=float(np.exp(np.percentile(ch[:, 0], 2.5))), P97=float(np.exp(np.percentile(ch[:, 0], 97.5))), e16=float(np.percentile(ch[:, 1], 16)), e84=float(np.percentile(ch[:, 1], 84)), acc=round(acc / nst, 3),
             altP=None if alt is None else round(alt[1], 2), alt_dchi2=None if alt is None else round((alt[0] - c) / k2, 1), jackP=[q[0] for q in jk], jacke=[q[1] for q in jk], chi2_scan=round(csc, 1))
    t, v, s = rvload(fr_); R['nrv'] = int(len(t))
    if len(t) > 8:
        one = np.ones((len(t), 1)); _, c0, _ = wls(one, v, s)
        xk, c1, ck = wls(np.column_stack([one, rvcurve(t, P, e, ph, w)]), v, s); kk = max(1, c1 / (len(t) - 2))
        ka = 2 * np.pi * (a0 / x[4]) * 149597870.7 * math.sin(math.radians(inc)) / (P * 86400) / math.sqrt(1 - e * e)
        Fs = (c0 - c1) / (c1 / (len(t) - 2)); R.update(K_lin=round(abs(xk[1]), 2), K_err=round(math.sqrt(ck[1, 1] * kk), 2), K_phot=round(ka, 2), rv_chi0=round(c0, 1), rv_chi1=round(c1, 1), rv_p=float(Fdist.sf(Fs, 1, len(t) - 2)))
        if len(t) >= 14:
            f2 = np.arange(1 / 4000, 1 / 15, 1 / (8 * T)); q, ar2 = rv_periodogram(t, v, s, f2); i = int(np.argmin(q)); near = np.abs(1 / f2 / P - 1) < .1
            Fk = ((c0 - q[i]) / 4) / (max(q[i], 1e-9) / (len(t) - 6)); R.update(rv_bestP=round(1 / f2[i], 1), rv_best_chi2=round(q[i], 1), rv_chi2_at_astP=(round(float(q[near].min()), 1) if near.any() else None), rv_F=round(Fk, 2))
            nb = 100; cnt = 0; 
            fs = f2[::3]
            q0 = rv_periodogram(t, v, s, fs)[0].min()
            for _ in range(nb):
                pm = rng.permutation(len(t)); vv = v[pm]; ss = s[pm]; cnt += (rv_periodogram(t, vv, ss, fs, (0, .5), (1, 8))[0].min() <= q0)
            R['rv_only_FAP'] = cnt / nb
    json.dump(R, open(fo, 'w')); print(json.dumps(R), flush=True)
