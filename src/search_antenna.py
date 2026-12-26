"""Step 7. Antenna pointing freed: workers 0-3 mass budget, worker 4 free axis.   search_antenna.py worker seconds
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import sys,time,math,glob; import numpy as np, photomodel as PM, invert as IV, tumble as TB
from scipy.optimize import least_squares
w,sec=int(sys.argv[1]),float(sys.argv[2]); ctrl=w==4; rng=np.random.default_rng(70+w); T0=time.time(); g=PM.geometry(); g0=dict(g,hga_r=0.); piv=np.array([g['hga_px'],0,g['hga_pz']])
N=[IV.Night(np.load(f'data/lc_night{k}.npz'),n,.03) for k,n in ((1,4),(2,2))]; lc,hc,x0,w0=IV.columns(2); hc[16:18]=0; x0[16:18]=0; lc=np.append(lc,0.); hc=np.append(hc,1.); x0=np.append(x0,.5); w0=np.append(w0,1/.2**2); Y=np.concatenate([n.y for n in N]); E=np.concatenate([n.e for n in N])
KEY=IV.KEYS if ctrl else IV.FULL; A=IV.attitude if ctrl else IV.attitude_full; r=[]; tabs={}; occ={}
for f in glob.glob(OUT+('/s2_real_*.npz' if ctrl else '/s4_*.npz')): z=np.load(f,allow_pickle=True); r+=[(c,d,x) for c,d,x in zip(z['c'],z['d'],z['x'])]
r.sort(key=lambda q:q[0]); r=r[:4] if ctrl else r[w::4][:7]
def tab(d):      # nearest wing angle for which the 10-material tables exist
    d=float((round(d/45)*45+180)%360-180); return d
def res(v,d,full=False):
    p=dict(zip(KEY,v)); p['dec']=float(np.clip(p['dec'],-90,90)); a,b=math.radians(v[-2]),math.radians(v[-1]); n=np.array([math.cos(a),math.sin(a)*math.cos(b),math.sin(a)*math.sin(b)]); c=piv+g['hga_arm']*n; B=occ[d]; C=[]
    for k,(m,t) in enumerate(zip(N,tabs[d]),1):
        R=A(p,k,m.ts,4.0); C.append(np.hstack([IV.lookup(R,m.S,m.O,t,m.nsub),IV.antenna(R,m.S,m.O,n,c,g['hga_r'],B[4],B[5],B[6],m.nsub)]))
    x,q=IV.fast_solve(np.vstack(C),Y,E,lc,hc,x0,w0); return (x,q) if full else (q if ctrl else np.concatenate([q,[(p['i1']-.70)/.08,(p['i2']-.86)/.05,p['tilt']/8]]))
sc=np.array([5,5,5,5,20,.05,.05,.01,.005,5,40,.01,5,40.,8,8] if ctrl else [5,5,5,5,5,.02,20,5,.02,.03,.03,2.,8,8]); out=[]; i=0
while time.time()-T0<sec:
    c0,d,v0=r[i%len(r)]; i+=1; d=tab(d)
    if d not in tabs: tabs[d]=np.load(OUT+f'/T_{d:.1f}.npy'); occ[d]=PM.build(g0,d,6,16)
    v0=np.array(v0,float); best=None
    for _ in range(30):
        v=np.append(v0,[math.degrees(math.acos(rng.uniform(-1,1))),rng.uniform(0,360)]); q=res(v,d); q=q@q
        if best is None or q<best[0]: best=(q,v)
    v=best[1]; J=lambda v:np.stack([(res(v+h,d)-res(v-h,d))/(2*h.max()) for h in np.diag(sc*.08)],1)
    def safe(v):
        if ctrl: v=v.copy(); v[5]=min(max(v[5],.45),.99) if v0[5]<1 else max(v[5],1.01)
        else: v=v.copy(); v[9]=min(max(v[9],.45),.93); v[10]=min(max(v[10],v[9]+.01,.72),.985)
        return res(v,d)
    s=least_squares(safe,v,jac=J,x_scale=sc,method='trf',max_nfev=12); out.append((2*s.cost,d,s.x,c0))
out.sort(key=lambda q:q[0]); np.savez(OUT+f'/s5_{w}.npz',c=[q[0] for q in out],d=[q[1] for q in out],x=[q[2] for q in out])
for c,d,v,c0 in out[:2]:
    p=dict(zip(KEY,v)); x,q=res(v,d,True); print(f"{'free axis ' if ctrl else 'mass budget'} n{len(out)} chi2 {c:.0f} (was {c0:.0f}) d{d:+.0f} pole ({p['ra']%360:.0f},{p['dec']:+.0f}) antenna {v[-2]%360:.0f},{v[-1]%360:.0f} albedo {x[-1]:.2f} "+(f"axis {p['th3']:.0f},{p['ph3']%360:.0f}" if ctrl else f"I {p['i1']:.2f}:{p['i2']:.2f} tilt {p['tilt']:.1f}")+f" front {x[0]:.2f}+{x[1]+x[2]:.2f} back {x[6]:.2f}+{x[7]+x[8]:.2f} white {x[21]:.2f}")
