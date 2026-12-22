"""python3 -I rvtest.py REPODIR : do RVS epoch velocities follow the astrometric ephemeris? weighted signed-K fit, F-test and 20000 permutations of (velocity, error) pairs over the observing times"""
import sys,json,glob,types,re,numpy as np,csv
from scipy.stats import f as Fd
N=sys.argv[1]; src=open(N+'/scripts/epoch_fit.py').read().split("for line in open(os.path.join(D, 'ids.txt'))")[0]; sys.argv=['x',N]; exec(src)
out=[]; LISTED={r['gaia_dr4'] for r in csv.DictReader(open(N+'/data/inputs.csv')) if r['listed']=='1'}
for f in sorted(glob.glob(N+'/data/fit/*.json')):
    d=json.load(open(f)); 
    if d['nrv']<9 or d['sid'] not in LISTED: continue
    t,v,s=rvload(f"{N}/data/epoch/EPOCH_PARAMETERS_RVS_SINGLE_{d['sid']}.csv"); a=Ast(load_ast(f"{N}/data/epoch/EPOCH_ASTROMETRY_{d['sid']}.csv"))
    # phase: refine at stored P,e
    c,P,e,ph=min(refine(a,d['P'],min(d['e'],.95),q) for q in np.arange(0,6.28,.5)); x,_=a.lin(P,e,ph); a0,inc,w=campbell(*x[5:9]); g=rvcurve(t,P,e,ph,w)
    W=1/s**2; gc=g-np.sum(W*g)/W.sum(); S=np.sum(W*gc*gc)
    def gain(v): vv=v-(v*W).sum(-1,keepdims=True)/W.sum(); return ((vv*W*gc).sum(-1))**2/S
    vc=v-np.sum(W*v)/W.sum(); c0=np.sum(W*vc**2); dg=gain(v[None])[0]; F=dg/((c0-dg)/(len(t)-2))
    n=20000; r=np.array([rng_.permutation(len(t)) for rng_ in [np.random.default_rng(3)] for _ in range(n)]); 
    Wp=W[r]; vp=v[r]; mv=(vp*Wp).sum(1,keepdims=True)/Wp.sum(1,keepdims=True); G=g[None]-(Wp*g).sum(1,keepdims=True)/Wp.sum(1,keepdims=True); gp=((vp-mv)*Wp*G).sum(1)**2/(Wp*G*G).sum(1)
    pperm=(1+np.sum(gp>=dg))/(n+1)
    out.append(dict(koi=d['koi'],n=len(t),K=round(abs(np.sum(W*gc*v)/S),2),eK=round(float(np.sqrt(max(1,(c0-dg)/(len(t)-2))/S)),2),chi0=round(float(c0),1),chi1=round(float(c0-dg),1),p_F=float('%.2g'%Fd.sf(F,1,len(t)-2)),p_perm=float('%.2g'%pperm),rv_onlyP=d['rv_bestP'],P=round(P,1))); print(out[-1],flush=True)
w_=csv.DictWriter(open(N+'/data/rvtest.csv','w'),fieldnames=list(out[0])); w_.writeheader(); w_.writerows(out)
