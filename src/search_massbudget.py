"""Step 6. Any torque-free state with the moments of the mass budget.   search_massbudget.py worker seconds
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import sys,time,math,glob; import numpy as np, photomodel as PM, invert as IV, tumble as TB
from scipy.optimize import least_squares
w,sec=int(sys.argv[1]),float(sys.argv[2]); rng=np.random.default_rng(900+w); T0=time.time()
N=[IV.Night(np.load(f'data/lc_night{k}.npz'),n,.03) for k,n in ((1,4),(2,2))]; lc,hc,x0,w0=IV.columns(2); hc[16:18]=0; x0[16:18]=0; Y=np.concatenate([n.y for n in N]); E=np.concatenate([n.e for n in N])
MI=np.load('data/inertia_prior.npy'); DS=np.arange(-180,180,45.); tabs={}
def tab(d): return tabs.setdefault(d,np.load(OUT+f'/T_{d:.1f}.npy'))
def res(v,tb):
    p=dict(zip(IV.FULL,v)); p['dec']=float(np.clip(p['dec'],-90,90)); r=IV.fast_solve(np.vstack([IV.lookup(IV.attitude_full(p,k,n.ts,4.0),n.S,n.O,t,n.nsub) for k,(n,t) in enumerate(zip(N,tb),1)]),Y,E,lc,hc,x0,w0)[1]
    return np.concatenate([r,[(p['i1']-.70)/.08,(p['i2']-.86)/.05,p['tilt']/8]])       # mass-budget prior
sc=np.array([5,5,5,5,5,.02,20,5,.02,.03,.03,2.]); out=[]; X=np.array([1.,0,0])
while time.time()-T0<sec:
    d=float(rng.choice(DS)); tb=tab(d); q=MI[rng.integers(len(MI))]; i1,i2=q[0],q[1]; I=np.array([i1,i2,1.]); best=None
    for j in range(45):
        if j%9==0:       # a new state of motion; then its phases
            u=rng.normal(size=3); u/=np.linalg.norm(u); mode=rng.random(); u=u if mode<.6 else np.array([.12*rng.normal(),.12*rng.normal(),rng.choice([-1,1])]); u/=np.linalg.norm(u)
            f=abs(IV.tumble_rate(u,I,X)); P1=107.8*107.804*f; P2=107.8*106.963*f; s=rng.choice([-1,1]); ra,de=(185+rng.normal()*14,rng.normal()*22) if s>0 else (10+rng.normal()*14,rng.normal()*22)
        v=np.array([ra,de,math.degrees(math.acos(u[2])),math.degrees(math.atan2(u[1],u[0])),rng.uniform(0,360),P1,rng.uniform(0,1500),rng.uniform(0,360),P2,i1,i2,0.]); r=res(v,tb); c=r@r
        if best is None or c<best[0]: best=(c,v)
    v=best[1]; lo=np.array([-900,-90,-200,-900,-900,v[5]*.97,-4000,-900,v[8]*.97,.45,.72,-22.]); hi=np.array([900,90,400,900,900,v[5]*1.03,6000,900,v[8]*1.03,.93,.985,22.])
    J=lambda v,t:np.stack([(res(np.clip(v+h,lo,hi),t)-res(np.clip(v-h,lo,hi),t))/(np.clip(v+h,lo,hi)-np.clip(v-h,lo,hi)).max() for h in np.diag(sc*.08)],1)
    s=least_squares(res,v,args=(tb,),jac=J,x_scale=sc,bounds=(lo,hi),max_nfev=16); out.append((2*s.cost,d,s.x))
out.sort(key=lambda q:q[0]); np.savez(OUT+f'/s4_{w}.npz',c=[q[0] for q in out],d=[q[1] for q in out],x=[q[2] for q in out])
