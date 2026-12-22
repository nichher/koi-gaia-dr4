"""python3 -I rv_uniform.py REPODIR : both permutation procedures on every velocity test. A = shuffle (velocity, error) pairs; B = shuffle normalised residuals of the no-binary model. Seed 5."""
import sys,json,glob,math,csv,numpy as np
N=sys.argv[1]; exec(open(N+'/scripts/epoch_fit.py').read().split("for line in open(os.path.join(D, 'ids.txt'))")[0])
I={r['gaia_dr4']:r for r in csv.DictReader(open(N+'/data/inputs.csv')) if r['listed']=='1'}
from scipy.optimize import minimize
def gain(v,s,M0,g):   # chi2 drop from adding g, vectorised over rows of v,s
    out=[]
    for a,b in zip(v,s):
        Q0,_=np.linalg.qr(M0/b[:,None]); z=a/b; h=g/b; h=h-Q0@(Q0.T@h); out.append((h@z)**2/(h@h))
    return np.array(out)
w=csv.writer(open(N+'/data/rv_uniform.csv','w',newline='')); w.writerow('koi,n,K,eK,K_exp,ratio,p_pairs,p_resid'.split(','))
for sid,r in I.items():
    J=json.load(open(f'{N}/data/fit/{sid}.json')); 
    t,v,s=rvload(f'{N}/data/epoch/EPOCH_PARAMETERS_RVS_SINGLE_{sid}.csv')
    if len(t)<9: print(r['koi'],'only',len(t),'velocities'); continue
    a=Ast(load_ast(f'{N}/data/epoch/EPOCH_ASTROMETRY_{sid}.csv'))
    if r['koi']=='7938.01': P,e=775.0912,.83532; ph=min(np.arange(0,6.2832,.002),key=lambda q:a.chi2(P,e,q))
    else: _,P,e,ph=min(refine(a,J['P'],min(J['e'],.95),q) for q in np.arange(0,6.28,.5))
    x,_=a.lin(P,e,ph); a0,inc,om=campbell(*x[5:9]); g=rvcurve(t,P,e,ph,om); Kx=2*np.pi*a0/x[4]*149597870.7*math.sin(math.radians(inc))/(P*86400)/math.sqrt(1-e*e); M0=np.ones((len(t),1))
    if r['koi']=='6108.01':
        def inn(q): k=min(abs(q[1]),.6); E=kepler(2*np.pi*t/q[0]-q[2],k); d=1-k*np.cos(E); return np.column_stack([np.ones_like(t),(np.cos(E)-k)/d,np.sqrt(1-k*k)*np.sin(E)/d])
        b=min((minimize(lambda q:wls(inn(q),v,s)[1],[9.3765,.05,q0],method='Nelder-Mead',options=dict(initial_simplex=[[9.3765,.05,q0],[9.3785,.05,q0],[9.3765,.12,q0],[9.3765,.05,q0+.5]],maxiter=3000)) for q0 in np.arange(0,6.3,.7)),key=lambda q:q.fun); M0=inn(b.x); x0,_,_=wls(M0,v,s); v=v-M0@x0
    X,c1,cov=wls(np.column_stack([M0,g]),v,s); K=abs(X[-1]); eK=math.sqrt(cov[-1,-1]*max(1,c1/(len(t)-M0.shape[1]-1)))
    G0=gain([v],[s],M0,g)[0]; rng=np.random.default_rng(5); n=20000; pr=[rng.permutation(len(t)) for _ in range(n)]
    pA=(1+np.sum(gain((v[q] for q in pr),(s[q] for q in pr),M0,g)>=G0))/(n+1)
    x0,_,_=wls(M0,v,s); f=M0@x0; res=(v-f)/s; pB=(1+np.sum(gain((f+s*res[q] for q in pr),(s for q in pr),M0,g)>=G0))/(n+1)
    row=[r['koi'],len(t),round(K,2),round(eK,2),round(Kx,2),round(K/Kx,2),float('%.2g'%pA),float('%.2g'%pB)]; w.writerow(row); print(*row,flush=True)
