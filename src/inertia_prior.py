"""Step 3. Moments of inertia from the mass budget (assumed split, wide ranges, published centre of mass) -> data/inertia_prior.npy.
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
# inertia tensor from component masses (assumed split, wide ranges), forced onto the published centre of mass
import numpy as np
r=np.random.default_rng(1); out=[]; XY=[]; n=40000
def thin(m,r0): return m*(np.dot(r0,r0)*np.eye(3)-np.outer(r0,r0))
for _ in range(n):
    u=r.uniform; mr=u(900,1700); mf=u(150,450); mw=u(35,90); mh=u(25,70); mt=u(150,300); ms=u(200,700); mb=u(700,1200); d=np.radians(u(-180,180)); T=[]
    T.append((mr,(u(.45,.8),0,0),np.diag([.5,.25,.25])*mr*u(13,25)))                      # reflector: radius of gyration^2 between solid-hub-weighted and uniform disc
    T.append((mf,(5.0,0,u(-.1,.1)),np.diag([.5*.39**2,.17,.17])*mf)); T.append((ms,(u(-1.2,-.4),0,u(-.1,.1)),np.diag([.253,.08,.253])*ms))
    T.append((mb,(-1.85,0,u(-.1,.1)),np.diag([.47,.28,.28])*mb)); T.append((mt,(-1.85,0,0),np.diag([1.35,.7,.7])*mt)); T.append((mh,(-3.0,0,2.5),np.eye(3)*.2*mh))
    c,s=np.cos(d),np.sin(d)
    for q in (1,-1):
        a=np.array([c,0,s]); b=np.array([-s,0,c]); I=mw*6.7**2/12*(np.eye(3)-np.outer([0,1,0],[0,1,0]))+mw*2.05**2/12*(np.eye(3)-np.outer(b,b)); T.append((mw,(-1.727,q*5.16,0),I))
    M=sum(t[0] for t in T); cm=sum(t[0]*np.array(t[1]) for t in T)/M
    if not(3300<M<4000 and abs(cm[0]+.16)<.12): continue
    I=sum(t[2]+thin(t[0],np.array(t[1])-cm) for t in T); w,v=np.linalg.eigh(I); xz=np.linalg.eigvalsh(I[np.ix_([0,2],[0,2])]); XY.append([xz[0]/xz[1],I[1,1]/xz[1]]); out.append([*(w/w[2]),w[2],*[np.degrees(np.arccos(min(1,abs(v[k,2])))) for k in range(3)],*[np.degrees(np.arccos(min(1,abs(v[k,1])))) for k in range(3)]])
o=np.array(out); q=lambda x:'%.3f (%.3f-%.3f)'%tuple(np.percentile(x,[50,2.5,97.5]))
print('INERTIA accepted',len(o),'| I1/I3',q(o[:,0]),'| I2/I3',q(o[:,1]),'| I3',np.percentile(o[:,3],[2.5,50,97.5]).round(-2)); print(' largest-moment axis to X/Y/Z deg:',[np.percentile(o[:,k],[2.5,50,97.5]).round(1).tolist() for k in (4,5,6)]); print(' middle axis to Y deg:',np.percentile(o[:,8],[2.5,50,97.5]).round(1).tolist())
P=1/np.sqrt((1-o[:,0])*(1-o[:,1])/(o[:,0]*o[:,1])); print(' predicted wobble/rotation for a turn about the largest axis:',np.percentile(P,[2.5,50,97.5]).round(2).tolist(),' observed 6.67')
np.save('data/inertia_prior.npy',o); XY=np.array(XY); np.save('data/inertia_xy.npy',XY); print(' Ix/Iz, Iy/Iz mean',XY.mean(0).round(3).tolist(),'sd',XY.std(0).round(3).tolist(),'corr %.2f'%np.corrcoef(XY.T)[0,1],'| Y smallest in %.0f %%, largest in %.1f %%'%(100*(XY[:,1]<XY[:,0]).mean(),100*(XY[:,1]>1).mean()),'| largest axis within 10 deg of Z in %.0f %%'%(100*(o[:,6]<10).mean()))
