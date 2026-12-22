"""python3 -I make_table.py PUBLICDIR -> results.csv, table.tex and the numbers quoted in the note"""
import csv,json,sys
from scipy.stats import beta
D=sys.argv[1]; rd=lambda f:list(csv.DictReader(open(D+'/data/'+f))); cp=lambda x,n,a:float(beta.ppf(1-a,x+1,n-x))
I=[r for r in rd('inputs.csv') if r['listed']=='1']; S={r['koi']:r for r in rd('stability.csv')}; V={}; B={}
for r in rd('robust_runs.csv'):
    if r['run']=='B': B[r['koi'],r['star']]=int(r['s1000'])
for r in rd('rvtest.csv'):
    for k in r['koi'].split(','): V[k]=dict(n=r['n'],K=r['K'],eK=r['eK'],p=float(r['p_perm']),Kp=json.load(open(f"{D}/data/fit/{[i for i in I if i['koi']==k or k=='6216.01'][0]['gaia_dr4']}.json"))['K_phot'] if any(i['koi']==k for i in I) else None)
for r in rd('rv_special.csv'): V[r['koi']]=dict(n=r['n'],K=r['K'],eK=r['eK'],p=float(r['p']),Kp=float(r['K_phot']))
o=[];T=[]
for r in I:
    k=r['koi']; s=S[k]; v=V.get(k); a,b=int(s['survivors_A']),int(s['survivors_B']); x=max(a,b); f=json.load(open(f"{D}/data/fit/{r['gaia_dr4']}.json")); pub=lambda c:float(r[c])
    m1=f"{r['m1_lo']}-{r['m1_hi']}"; m2=f"{r['m2_lo']}-{r['m2_hi']}"
    if r['m_inner_lo']: m1=f"{pub('m1_lo')+pub('m_inner_lo'):.2f}-{pub('m1_hi')+pub('m_inner_hi'):.2f}"; m2=f"{pub('m_outer_lo'):.2f}-{pub('m_outer_hi'):.2f}"
    P,e=(pub('P_used'),pub('e_used')) if r['P_used'] else (f['P'],f['e']); sp=pub('P_used_err') if r['P_used'] else (f['P84']-f['P16'])/2
    ok=bool(v) and v['p']<.05/15
    o.append(dict(koi=k,kic=r['kic'],gaia_dr4=r['gaia_dr4'],P_koi=r['P_koi'],koi_score=r['koi_score'],koi_snr=r['koi_snr'],orbit_used=r['orbit_used'],P_bin=round(P,2),P_bin_err=round(sp,2),e_bin=round(e,3),i_bin=f['inc'],M1=m1,M2=m2,P_cat=round(pub('P_cat'),2),e_cat=round(pub('e_cat'),3),significance=round(pub('significance'),1),gof_F2=round(pub('gof_F2'),2),own_chi2=f['chi2'],own_dof=f['dof'],own_chi2_single=f['chi2_5'],P_own=f['P'],e_own=f['e'],Pmax_p97_5=s['Pmax_p97.5'],Pmin_cb_p2_5=s['Pmin_cb_p2.5'],margin=round(float(r['P_koi'])/float(s['Pmax_p97.5']),2),survivors_A=a,survivors_B=b,n_per_star=200,upper95_worst_star=round(cp(x,200,.05),4),survivors1000_A=B[k,'A'],survivors1000_B=B[k,'B'],upper95_worst_star_1000=round(cp(max(B[k,'A'],B[k,'B']),1000,.05),4),n_rv=v['n'] if v else '',K_fit=v['K'] if v else '',K_err=v['eK'] if v else '',K_expected=v['Kp'] if v else '',p_rv=v['p'] if v else '',L24=r['L24'][0]))
    pr='\\nodata' if not v else '$<10^{-4}$' if v['p']<.9e-4 else ('%.4f'%v['p'] if v['p']<.01 else '%.2f'%v['p'])
    T.append(f"{k} & {r['kic']} & {float(r['P_koi']):.1f} & {P:.1f} & {e:.2f} & {f['inc']:.0f} & {m1.replace('-','--')} & {m2.replace('-','--')} & {float(s['Pmax_p97.5']):.0f} & {float(s['Pmin_cb_p2.5']):.0f} & {B[k,'A']}, {B[k,'B']} & {pr} & {r['L24'][0]} \\\\")
w=csv.DictWriter(open(D+'/results.csv','w'),fieldnames=list(o[0])); w.writeheader(); w.writerows(o); open(D+'/table.tex','w').write('\n'.join(T)+'\n')
print('\n'.join(T)); print('margin min',min((q['margin'],q['koi']) for q in o),'cb min',min(float(q['Pmin_cb_p2_5'])/float(q['P_koi']) for q in o))
A=[q for q in o if q['p_rv']!='']; print('rv tested',len(A),'pass Bonferroni',[(q['koi'],q['K_fit'],q['K_err'],q['K_expected'],round(float(q['K_fit'])/float(q['K_expected']),2),q['p_rv']) for q in A if q['p_rv']<.05/15]); print('not',[(q['koi'],q['K_fit'],q['K_err'],q['K_expected'],q['p_rv']) for q in A if q['p_rv']>=.05/15])
x=max(max(q['survivors_A'],q['survivors_B']) for q in o); y=max(max(q['survivors1000_A'],q['survivors1000_B']) for q in o); print('worst of 1000:',y,'95%% upper %.3f, corrected for 38 star-trials %.3f'%(cp(y,1000,.05),cp(y,1000,.05/38))); print('worst of the first 200:',x,'/200 95%% upper %.3f, corrected for 38 star-trials %.3f'%(cp(x,200,.05),cp(x,200,.05/38))); print('max |Pown/Pcat-1|',max(abs(q['P_own']/q['P_cat']-1) for q in o),'e diffs',[(q['koi'],q['e_own'],q['e_cat']) for q in o if abs(q['e_own']-q['e_cat'])>.05],'min dchi2',min(q['own_chi2_single']-q['own_chi2'] for q in o))
