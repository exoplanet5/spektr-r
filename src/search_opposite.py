# mass budget, opposite sense: hop search kept on the half of the sky around RA 194
import sys,json,math,time,glob; import numpy as np, posterior as Q, tumble as TB
w=int(sys.argv[1]); rng=np.random.default_rng(w); P=Q.Problem('C',dstep=15.,half=12,M=dict(model='mass',delta=0.,x=[0.]*14)); T0=time.time(); S=[]; U=TB.unit(194,8)
for f in glob.glob('data/search/s5_[0-3].npz'): z=np.load(f); S+=[(c,np.append(x,(d+180)%360-180)) for c,d,x in zip(z['c'],z['d'],z['x']) if TB.unit(x[0],x[1])@U>.7]
S=[v for _,v in sorted(S,key=lambda q:q[0])[w::5][:3]]; W=np.array([12,12,3,60,40,.05,150,40,.03,.08,.04,6,50,90,50.]); best=cur=None; n=0
while time.time()-T0<48:
    if n<len(S): v=S[n].copy()
    else:
        c=[]
        for _ in range(25): v=cur[1]+W*rng.normal(size=15)*(rng.random(15)<.35); v[-1]=(v[-1]+180)%360-180; v[9:11]=np.clip(v[9:11],.5,.97); c.append((float((P.residual(v)**2).sum()),v))
        v=min(c,key=lambda q:q[0])[1]
    v[-1]=np.clip(v[-1],-179,164); v[-3]=np.clip(v[-3],-15,195); s=Q.refine(P,v,7); n+=1; r=(2*s.cost,s.x)
    if TB.unit(s.x[0],np.clip(s.x[1],-90,90))@U<.7: continue
    if best is None or r[0]<best[0]: best=r
    if cur is None or r[0]<cur[0] or rng.random()<math.exp(-(r[0]-cur[0])/12): cur=r
d=dict(zip(P.names,best[1])); print(f"opposite sense, mass budget: objective {best[0]:.0f} hops {n} pole ({d['ra']%360:.0f},{d['dec']:+.0f}) I {d['i1']:.2f}:{d['i2']:.2f} tilt {d['tilt']:+.0f} wing {d['delta']:+.0f}"); json.dump(dict(objective=best[0],x=best[1].tolist()),open(f'data/search/opp_{w}.json','w'))
