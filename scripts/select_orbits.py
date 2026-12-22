"""python3 -I select_orbits.py REPODIR : census of all KOIs whose host has a DR4 orbit -> data/selection_all.csv, data/selection_candidates.csv
Usable orbit: Orbital/AstroSpectroSB1 with significance >= 10 and gof < 15; SB1/SB2 with significance >= 10; eclipsing solution types with no cut (they only occur on false positives).
Period match = within 2% of P_b, P_b/2 or 2 P_b. zone: match; forb_cons and forb_nom = between the nominal Holman & Wiegert limits at catalogue values
(forb_cons: also beyond 1.64 x and below 0.46 x those limits, a label that the final list does not use); allowed. The final list is made by list_rule.py."""
import csv,sys,math,collections,json
import numpy as np
N=sys.argv[1]
def fl(x):
    try: v=float(x); return v if math.isfinite(v) else None
    except: return None
koi=collections.defaultdict(list)
for r in csv.DictReader(open(N+'/data/selection/koi.csv')): koi[r['kepid']].append(r)
host={}
for r in csv.DictReader(open(N+'/data/selection/hosts.csv')): host.setdefault(r['source_id'],r['kepid'])
mas=collections.defaultdict(list)
for r in csv.DictReader(open(N+'/data/selection/nss_masses.csv')): mas[r['source_id']].append(r)
aS=lambda mu,e:max(1e-4,.464-.380*mu-.631*e+.586*mu*e+.150*e*e-.198*mu*e*e)
aP=lambda mu,e:1.6+5.1*e-2.22*e*e+4.12*mu-4.27*e*mu-5.09*mu*mu+4.61*(e*mu)**2
rows=[]
for tab in('nss_two_body_orbit','nss_two_body_orbit_supp'):
  for r in csv.DictReader(open(f'{N}/data/selection/{tab}.csv')):
    st=r['solution_type']; P=fl(r['period']); sig=fl(r['significance']) or 0; g=fl(r['gof'])
    if not P: continue
    e=min(fl(r['eccentricity']) or 0,.95)
    good=(st in('Orbital','AstroSpectroSB1') and sig>=10 and (g is None or g<15)) or (st in('SB1','SB2','EclipsingSpectroSB1','EclipsingSpectroSB2','EclipsingBinary') and (sig>=10 or st.startswith('Ecl')))
    M=mas[r['source_id']]; m1=next((fl(m['m1']) for m in M if fl(m['m1'])),None); m2=next((fl(m['m2']) or fl(m['m2_lower']) for m in M if fl(m['m2']) or fl(m['m2_lower'])),None)
    kid=host[r['source_id']]; m1=m1 or fl(koi[kid][0]['koi_smass']) or 1.; fm=fl(r['mass_function'])
    if m2 is None and fm:
        m2=.1
        for _ in range(60): m2=(fm*(m1+m2)**2)**(1/3)
    m2=m2 or .3
    lo=lambda mh,mo:P*aS(mo/(mh+mo),e)**1.5*math.sqrt((mh+mo)/mh)
    mm=[m2,max(m2,m1)] if st!='SB2' else [m2]
    PS=max(max(lo(m1,x),lo(x,m1)) for x in mm); mu=min(m2/(m1+m2),.5); PP=min(P*aP(x/(m1+x),e)**1.5 for x in mm)
    for k in koi[kid]:
        p=float(k['koi_period']); match=min(abs(p/P-1),abs(2*p/P-1),abs(p/2/P-1))<.02
        z='match' if match else 'forb_cons' if 1.64*PS<p<max(.46*PP,P*(1+e)**1.5) else 'forb_nom' if PS<p<PP else 'allowed'
        rows.append(dict(kepid=kid,koi=k['kepoi_name'],name=k['kepler_name'],disp=k['koi_disposition'],P_koi=p,score=k['koi_score'],snr=k['koi_model_snr'],prad=k['koi_prad'],sol=st,sig=round(sig,1),gof=g,P_b=round(P,3),e=round(e,3),m1=round(m1,2),m2=round(m2,2),PS=round(PS,2),PP=round(PP,1),good=good,zone=z))
for f,q in(('selection_all',rows),('selection_candidates',[r for r in rows if r['good'] and r['disp']=='CANDIDATE'])):
    w=csv.DictWriter(open(f'{N}/data/{f}.csv','w'),fieldnames=list(rows[0]),lineterminator='\n'); w.writeheader(); w.writerows(q)
print('All KOIs with a DR4 orbit row:',len({r['koi'] for r in rows}),'hosts',len({r['kepid'] for r in rows}))
for d in('CONFIRMED','CANDIDATE','FALSE POSITIVE'):
    R=[r for r in rows if r['good'] and r['disp']==d]; b=collections.defaultdict(set)
    for r in R: b[r['koi']].add(r['zone'])
    pr=('match','forb_cons','forb_nom','allowed'); c=collections.Counter(next(z for z in pr if z in s) for s in b.values())
    print(d,'KOIs with usable orbit',len(b),'hosts',len({r['kepid'] for r in R}),dict(c))
for r in rows:
    if r['disp']=='CONFIRMED' and (r['good'] or r['zone']!='allowed'): print('CONF',{k:r[k] for k in('koi','name','P_koi','sol','sig','P_b','e','PS','PP','good','zone')})
for r in rows:
    if r['disp']=='CANDIDATE' and r['good'] and (r['sol'] not in('Orbital','AstroSpectroSB1')): print('CAND-spec',{k:r[k] for k in('koi','P_koi','score','snr','prad','sol','sig','P_b','e','m1','m2','PS','PP','zone')})
