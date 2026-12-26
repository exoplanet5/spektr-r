"""Step 5. Full time series with a small wobble, from the solutions of step 4.   search_wobble.py real|synth worker workers seconds
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import sys,time,math,glob; import numpy as np, photomodel as PM, invert as IV, tumble as TB
from scipy.optimize import least_squares
mode,w,nw,sec=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); rng=np.random.default_rng(50+w); T0=time.time()
N=[IV.Night(np.load(f'data/lc_night{k}.npz'),n,f) for k,n,f in ((1,4,.03),(2,2,.03))]; AL=(.2,.45); al=np.tile(AL,(PM.NMAT,1)); lc,hc,x0,w0=IV.columns(2); hc[16:18]=0; x0[16:18]=0
truth=dict(ra=230.,dec=35.,th3=80.,ph3=100.,kap=20.,i1=.76,ratio=6.67,amp=.03,P_1=107.804,phi_1=40.,chi_1=10.,P_2=106.96,phi_2=200.,chi_2=70.); xs=np.array([.35,.05,.2, .2,.1,.2, .15,.05,.2, .15,.1,.1, .15,.05,.2, .02,0,0, .2,0,.05, .5,0,.04, .5,.1,0, .5,.1,0])
if mode=='synth':
    b=PM.build(PM.geometry(),-60,12,48); q=np.random.default_rng(99)
    for k,n in enumerate(N,1):
        R=IV.attitude(truth,k,n.ts,0.5); n.y=PM.basis(np.einsum('tji,tj->ti',R,n.S),np.einsum('tji,tj->ti',R,n.O),*b,al).reshape(len(n.t),n.nsub,-1).mean(1)@xs+q.normal(size=len(n.t))*n.e
r=np.concatenate([np.load(f)['r'] for f in glob.glob(OUT+f'/s1_{mode}_*.npz')]); r=r[r[:,0].argsort()]; cand=[]
for o in r:             # distinct stage-1 solutions: pole or wing angle differs
    u=TB.unit(o[2],max(-90,min(90,o[3])))
    if all(o[1]!=g[0][1] or math.degrees(math.acos(np.clip(u@g[1],-1,1)))>12 for g in cand): cand.append((o,u))
    if len(cand)>=(6 if mode=='synth' else 48): break
cand=cand[w::nw]; tabs={}; Y=np.concatenate([n.y for n in N]); E=np.concatenate([n.e for n in N])
def par(v): p=dict(zip(IV.KEYS,v)); p['dec']=float(np.clip(p['dec'],-90,90)); return p
def res(v,tab):
    p=par(v); return IV.fast_solve(np.vstack([IV.lookup(IV.attitude(p,k,n.ts,4.0),n.S,n.O,tb,n.nsub) for k,(n,tb) in enumerate(zip(N,tab),1)]),Y,E,lc,hc,x0,w0)[1]
sc=np.array([5,5,5,5,20,.05,.05,.01,.005,5,40,.01,5,40.]); out=[]; i=0
while time.time()-T0<sec:
    o,_=cand[i%len(cand)]; big=(i//len(cand))%2==0; i+=1; d=o[1]; tab=tabs.setdefault(d,np.load(OUT+f'/T_{d:.1f}.npy'))
    lo=np.array([-900,-90,-60,-900,-900,.45 if big else 1.01,6.4,0,107.72,-900,-900,106.88,-900,-900.]); hi=np.array([900,90,240,900,900,.99 if big else 2.3,6.95,.12,107.89,900,900,107.04,900,900.])
    # the spin phase of stage 1 refers to t = 0 of each night; the wobble model starts 15 s earlier
    c=[]
    for _ in range(14):
        v=np.array([o[2],o[3],o[4],o[5],rng.uniform(0,180),rng.uniform(.55,.95) if big else rng.uniform(1.06,2.1),rng.uniform(6.5,6.85),rng.uniform(.005,.04),107.804,o[6]-15/107.804*360,rng.uniform(0,360),106.96,o[7]-15/106.96*360,rng.uniform(0,360)]); q=res(np.clip(v,lo,hi),tab); c.append((q@q,v))
    v=np.clip(min(c,key=lambda q:q[0])[1],lo+1e-6,hi-1e-6)
    J=lambda v,t:np.stack([(res(np.clip(v+h,lo,hi),t)-res(np.clip(v-h,lo,hi),t))/(np.clip(v+h,lo,hi)-np.clip(v-h,lo,hi)).max() for h in np.diag(sc*.1)],1)
    s=least_squares(res,v,args=(tab,),jac=J,x_scale=sc,bounds=(lo,hi),max_nfev=22); out.append((2*s.cost,d,'max' if big else 'min',s.x))
out.sort(key=lambda q:q[0]); np.savez(OUT+f'/s2_{mode}_{w}.npz',c=[q[0] for q in out],d=[q[1] for q in out],m=[q[2] for q in out],x=[q[3] for q in out])
for c,d,m,v in out[:3]:
    p=par(v); print(f"{mode} w{w} n{len(out)} chi2 {c:6.0f}/{len(Y)} delta {d:+.0f} {m} pole ({p['ra']%360:5.1f},{p['dec']:+5.1f}) axis {p['th3']:.0f},{p['ph3']%360:.0f} i1 {p['i1']:.2f} ratio {p['ratio']:.3f} amp {p['amp']:.3f} P {p['P_1']:.4f} {p['P_2']:.4f}"+(f" err {math.degrees(math.acos(np.clip(TB.unit(p['ra'],p['dec'])@TB.unit(230,35),-1,1))):.1f}" if mode=='synth' else ''),flush=True)
