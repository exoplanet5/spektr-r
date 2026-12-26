"""Step 4. Steady spin on phase-binned curves, many starts.   search_spin.py real|synth seconds wing_angle ...
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import sys,time,math; import numpy as np, photomodel as PM, invert as IV, tumble as TB
from scipy.optimize import least_squares
mode=sys.argv[1]; ds=[float(a) for a in sys.argv[3:]]; sec=float(sys.argv[2])/len(ds); rng=np.random.default_rng(int(abs(ds[0]))+7)
N=[IV.Night(np.load(f'data/lc_night{k}.npz'),n,f) for k,n,f in ((1,5,.03),(2,3,.03))]; PP=(107.804,106.96); AL=(.2,.45); al=np.tile(AL,(PM.NMAT,1)); lo,hi,x0,w0=IV.columns(2); lo[16:18]=hi[16:18]=x0[16:18]=0
truth=dict(ra=230.,dec=35.,th3=80.,ph3=100.,kap=20.,i1=.76,ratio=6.67,amp=.03,P_1=107.804,phi_1=40.,chi_1=10.,P_2=106.96,phi_2=200.,chi_2=70.); xs=np.array([.35,.05,.2, .2,.1,.2, .15,.05,.2, .15,.1,.1, .15,.05,.2, .02,0,0, .2,0,.05, .5,0,.04, .5,.1,0, .5,.1,0])
if mode=='synth':
    b=PM.build(PM.geometry(),-60,12,48); q=np.random.default_rng(99)
    for k,n in enumerate(N,1):
        R=IV.attitude(truth,k,n.ts,0.5); n.y=PM.basis(np.einsum('tji,tj->ti',R,n.S),np.einsum('tji,tj->ti',R,n.O),*b,al).reshape(len(n.t),n.nsub,-1).mean(1)@xs+q.normal(size=len(n.t))*n.e
NB=36; Y=[];E=[];PH=[];SS=[];OO=[]
for n,P in zip(N,PP):       # phase bins, error = scatter of the bin (it contains the wobble)
    f=(n.t/P)%1; k=(f*NB).astype(int); sub=(np.arange(5)-2)/5*n.texp/P
    for j in range(NB):
        m=k==j
        if m.sum()>=4: w=1/n.e[m]**2; Y.append((w*n.y[m]).sum()/w.sum()); E.append(math.hypot(max(n.y[m].std(),1/math.sqrt(w.sum()/m.sum()))/math.sqrt(m.sum()),.03*Y[-1]+.03)); PH.append(2*np.pi*(f[m].mean()+sub))
    SS.append(n.S[len(n.S)//2]); OO.append(n.O[len(n.O)//2]); n.nb=len(Y)
n1=N[0].nb; Y=np.array(Y);E=np.array(E);PH=np.array(PH); ph=[PH[:n1].ravel(),PH[n1:].ravel()]; SO=[(np.tile(s,(len(p),1)),np.tile(o,(len(p),1))) for s,o,p in zip(SS,OO,ph)]
def res(v,tab):
    L=TB.unit(v[0],v[1]); a,b=np.radians(v[2:4]); e3=np.array([math.cos(a),math.sin(a)*math.cos(b),math.sin(a)*math.sin(b)])
    C=np.vstack([IV.lookup(IV.spin_matrices(L,e3,p+math.radians(v[4+k])),SO[k][0],SO[k][1],tab[k],5) for k,p in enumerate(ph)]); return IV.fast_solve(C,Y,E,lo,hi,x0,w0)[1]
allr=[]
for d in ds:
    tab=np.load(OUT+f'/T_{d:.1f}.npy'); T0=time.time(); out=[]
    while time.time()-T0<sec:
        c=[]
        for _ in range(12):
            u=rng.normal(size=3);u/=np.linalg.norm(u); v=np.array([math.degrees(math.atan2(u[1],u[0])),math.degrees(math.asin(u[2])),math.degrees(math.acos(rng.uniform(-1,1))),rng.uniform(0,360),rng.uniform(0,360),rng.uniform(0,360)]); r=res(v,tab); c.append((r@r,v))
        v=min(c,key=lambda q:q[0])[1]; s=least_squares(res,v,args=(tab,),x_scale=[10,10,10,10,20,20],diff_step=None,jac=lambda v,t:np.stack([(res(v+h,t)-res(v-h,t))/2. for h in np.eye(6)],1),max_nfev=25); out.append((2*s.cost,d,*s.x))
    out.sort(); allr+=out; got=[]
    for o in out:
        u=TB.unit(o[2],max(-90,min(90,o[3])))
        if all(math.degrees(math.acos(np.clip(u@g[1],-1,1)))>12 for g in got): got.append((o,u))
        if len(got)==3: break
    hits=sum(o[0]<out[0][0]+3 for o in out)
    print(f"{mode} delta {d:+5.1f}: {len(out)} starts, best reached {hits}x | "+' | '.join(f"chi2 {o[0]:.0f} pole ({math.degrees(math.atan2(u[1],u[0]))%360:.0f},{math.degrees(math.asin(u[2])):+.0f}) axis {o[4]:.0f},{o[5]%360:.0f}"+(f" err {math.degrees(math.acos(np.clip(u@TB.unit(230,35),-1,1))):.0f}" if mode=='synth' else '') for o,u in got),flush=True)
np.savez(OUT+f'/s1_{mode}_{ds[0]}.npz',r=np.array(allr),n=len(Y)); print(f'   bins {len(Y)}')
