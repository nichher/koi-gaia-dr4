"""python3 -I rv_special.py REPODIR : KOI-7938 with DR4 catalogue P,e ; KOI-6108 outer orbit after inner-pair removal, permutation test on normalised residuals (rvtest.py shuffles velocity and error together)"""
import sys,csv,json,math,numpy as np
N=sys.argv[1]; exec(open(N+'/scripts/epoch_fit.py').read().split("for line in open(os.path.join(D, 'ids.txt'))")[0])
def test(t,v,s,g,M0,n=20000,seed=3):
    M=np.column_stack([M0,g]); x,c1,cov=wls(M,v,s); x0,c0,_=wls(M0,v,s); res=(v-M0@x0)/s; fit=(M0@x0)/s; Ms=M/s[:,None]; M0s=M0/s[:,None]
    Q1,_=np.linalg.qr(Ms); Q0,_=np.linalg.qr(M0s); rng=np.random.default_rng(seed); cnt=0
    for _ in range(n):
        z=fit+res[rng.permutation(len(t))]; cnt+=(((Q1.T@z)**2).sum()-((Q0.T@z)**2).sum())>=c0-c1
    return dict(K=round(abs(x[-1]),2),eK=round(math.sqrt(cov[-1,-1]*max(1,c1/(len(t)-M.shape[1]))),2),chi0=round(c0,1),chi1=round(c1,1),n=len(t),count=int(cnt),p=(cnt+1)/(n+1))
def load(sid): return rvload(f'{N}/data/epoch/EPOCH_PARAMETERS_RVS_SINGLE_{sid}.csv'),Ast(load_ast(f'{N}/data/epoch/EPOCH_ASTROMETRY_{sid}.csv'))
from scipy.optimize import minimize_scalar
OUT=[]
(t,v,s),a=load('2128066826712468096'); P,e=775.0912,.83532; ph=min(np.arange(0,6.2832,.002),key=lambda q:a.chi2(P,e,q)); x,_=a.lin(P,e,ph); a0,inc,w=campbell(*x[5:9]); g=rvcurve(t,P,e,ph,w)
Z=test(t,v,s,g,np.ones((len(t),1))); Z.update(koi='7938.01',K_phot=round(2*np.pi*a0/x[4]*149597870.7*math.sin(math.radians(inc))/(P*86400)/math.sqrt(1-e*e),1)); OUT.append(Z)
print('7938 astrometric chi2',round(a.chi2(P,e,ph),1),a.n,'K_phot %.1f'%(2*np.pi*a0/x[4]*149597870.7*math.sin(math.radians(inc))/(P*86400)/math.sqrt(1-e*e)),Z)
(t,v,s),a=load('2100261792551181824'); J=json.load(open(N+'/data/fit/2100261792551181824.json'))
_,P,e,ph=min(refine(a,J['P'],J['e'],q) for q in np.arange(0,6.28,.5)); x,_=a.lin(P,e,ph); w=campbell(*x[5:9])[2]; g=rvcurve(t,P,e,ph,w)
def inn(q): E=kepler(2*np.pi*t/q[0]-q[2],min(abs(q[1]),.6)); d=1-min(abs(q[1]),.6)*np.cos(E); k=min(abs(q[1]),.6); return np.column_stack([np.ones_like(t),(np.cos(E)-k)/d,np.sqrt(1-k*k)*np.sin(E)/d])
b=min((minimize(lambda q:wls(inn(q),v,s)[1],[9.3765,.05,q0],method='Nelder-Mead',options=dict(initial_simplex=[[9.3765,.05,q0],[9.3785,.05,q0],[9.3765,.12,q0],[9.3765,.05,q0+.5]],maxiter=3000)) for q0 in np.arange(0,6.3,.7)),key=lambda r:r.fun)
Z=test(t,v,s,g,inn(b.x)); Z.update(koi='6108.01',K_phot=J['K_phot']); OUT.append(Z); print('6108 outer orbit, inner orbit held at its own best fit',b.x,Z)
with open(N+'/data/rv_special.csv','w') as fo: w=csv.DictWriter(fo,fieldnames=list(OUT[0])); w.writeheader(); w.writerows(OUT)
