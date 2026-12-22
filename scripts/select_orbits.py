"""python3 -I context.py NOTEDIR : census of all KOIs on DR4-orbit hosts. Quality: Orbital/AstroSpectroSB1 sig>=10, gof<15 ; SB1/SB2 sig>=10. Period-match = 2% of P_b or P_b/2.
HW99 with factor 1.64 in period on S-type and 0.46 on P-type limits (conservative), nominal also given."""
import csv,sys,math,collections,json
import numpy as np
N=sys.argv[1]
def fl(x):
    try: v=float(x); return v if math.isfinite(v) else None
    except: return None
koi=collections.defaultdict(list)
for r in csv.DictReader(open(N+'/../data/koi_cum.csv')): koi[r['kepid']].append(r)
host={}
for r in csv.DictReader(open(N+'/../data/hosts_dr4.csv')): host.setdefault(r['source_id'],r['kepid'])
sup={r['kepid']:r for r in csv.DictReader(open(N+'/../verify/dl_nea/ks_sup.csv'))}
mas=collections.defaultdict(list)
for r in csv.DictReader(open(N+'/data/hosts_nss_masses.csv')): mas[r['source_id']].append(r)
aS=lambda mu,e:max(1e-4,.464-.380*mu-.631*e+.586*mu*e+.150*e*e-.198*mu*e*e)
aP=lambda mu,e:1.6+5.1*e-2.22*e*e+4.12*mu-4.27*e*mu-5.09*mu*mu+4.61*(e*mu)**2
rows=[]
for tab in('nss_two_body_orbit','nss_two_body_orbit_supp'):
  for r in csv.DictReader(open(f'{N}/data/hosts_{tab}.csv')):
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
w=csv.DictWriter(open(N+'/data/context.csv','w'),fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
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
