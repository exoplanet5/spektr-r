"""Physics tests of the forward model.   test_photomodel.py analytic|mesh|shadow
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
import sys,time,math; sys.path.insert(0,'src')
import numpy as np, photomodel as PM
what=sys.argv[1]; T0=time.time(); rng=np.random.default_rng(3)
def rays(n,phase):
    s=rng.normal(size=(n,3)); s/=np.linalg.norm(s,axis=1)[:,None]; u=np.cross(s,rng.normal(size=(n,3))); u/=np.linalg.norm(u,axis=1)[:,None]
    return s, math.cos(phase)*s+math.sin(phase)*u
g=PM.geometry(); al=np.full((PM.NMAT,1),0.3)
if what=='analytic':
    # Lambert + GGX sphere from the same kernel (no occluders): phase law and energy
    n=20000; i=np.arange(n)+.5; z=1-2*i/n; ph=math.pi*(1+5**.5)*i; N=np.c_[np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z]
    none=(np.array([4.,1e-6]),np.zeros((0,8)),np.zeros((0,12))); a=np.full(n,4*math.pi/n); m=np.zeros(n,np.int64)
    P=N*1.0+np.array([1e3,0,0])
    for p in (38.7,53.6,90):
        r=math.radians(p); s,o=rays(1,r); x=PM.basis(s,o,P,N,a,m,*none,al)[0,0,0]; ex=2/3*((math.pi-r)*math.cos(r)+math.sin(r))
        print(f'Lambert sphere phase {p}: {x:.5f} analytic {ex:.5f} rel {x/ex-1:+.1e}')
    for a0 in (0.1,0.3,0.6):   # directional albedo of the specular lobe on a flat facet must be <= F0
        for inc in (0,30,60):
            k=400000; i=np.arange(k)+.5; z=i/k; ph=math.pi*(1+5**.5)*i; O=np.c_[np.sqrt(1-z*z)*np.cos(ph),np.sqrt(1-z*z)*np.sin(ph),z]
            S1=np.tile([math.sin(math.radians(inc)),0,math.cos(math.radians(inc))],(k,1)); al1=np.full((PM.NMAT,1),a0)
            b=PM.basis(S1,O,np.array([[1e3,0,0.]]),np.array([[0,0,1.]]),np.ones(1),np.zeros(1,np.int64),*none,al1)[:,0,1]
            print(f'  GGX alpha {a0} incidence {inc}: reflected fraction {b.mean()*2*math.pi/math.pi/S1[0,2]:.4f}')
if what=='mesh':
    s,o=rays(4000,math.radians(45)); ref=PM.basis(s,o,*PM.build(g,20,40,160),al)
    for nr,ns in ((6,24),(8,32),(12,48),(16,64)):
        B=PM.build(g,20,nr,ns); PM.basis(s[:10],o[:10],*B,al); a=time.perf_counter(); x=PM.basis(s,o,*B,al); dt=time.perf_counter()-a
        w=np.array([.3,.3,.16,.2,.2,.05,.2,.3,.3,.3]); d=(x[:,:,0]-ref[:,:,0])@w; q=(x[:,:,1]-ref[:,:,1])@w
        print(f'mesh {nr}x{ns}: {len(B[0])} facets, {dt*1e6/4000:.1f} us/attitude (all threads); rms error diffuse {d.std():.3f} m2 of {(ref[:,:,0]@w).mean():.2f}, specular {q.std():.3f} of {(ref[:,:,1]@w).mean():.2f}')
if what=='shadow':
    # brute force: triangulate every part with trimesh and compare the shadow test on random rays
    import trimesh
    B=PM.build(g,20); P,N=B[0],B[1]; f,R=g['f'],g['R']; parts=[]
    nr,ns=60,180; V=[[r*r/4/f,r*math.cos(2*math.pi*k/ns),r*math.sin(2*math.pi*k/ns)] for r in np.linspace(1e-3,R,nr) for k in range(ns)]
    Fq=[t for i in range(nr-1) for k in range(ns) for t in ((i*ns+k,(i+1)*ns+k,(i+1)*ns+(k+1)%ns),(i*ns+k,(i+1)*ns+(k+1)%ns,i*ns+(k+1)%ns))]
    parts.append(trimesh.Trimesh(V,Fq,process=False))
    for C in B[5]: parts.append(trimesh.creation.icosphere(4,C[7]).apply_translation(C[:3]) if C[6]<0 else trimesh.creation.cylinder(C[7],sections=96,segment=[C[:3],C[:3]+C[3:6]*C[6]]))
    for C in B[6]:
        c,n,u=C[:3],C[3:6],C[6:9]; v=np.cross(n,u); k=64 if C[11] else 4
        an=np.arange(64)*2*math.pi/64; q=np.array([c+C[9]*(math.cos(a)*u+math.sin(a)*v) for a in an]) if C[11] else np.array([c+a*C[9]*u+b*C[10]*v for a,b in ((-1,-1),(1,-1),(1,1),(-1,1))])
        parts.append(trimesh.Trimesh(np.vstack([q,c]),[(i,(i+1)%k,k) for i in range(k)],process=False))
    T=np.concatenate([p.triangles for p in parts]); v0=T[:,0]; e1=T[:,1]-v0; e2=T[:,2]-v0
    n=1200; i=rng.integers(len(P),size=n); d=rng.normal(size=(n,3)); d/=np.linalg.norm(d,axis=1)[:,None]; d[(d*N[i]).sum(1)<0]*=-1; bad=tot=0
    for a,b in zip(i,d):
        h=np.cross(b,e2); det=(e1*h).sum(1); ok=abs(det)>1e-14; iv=np.where(ok,1/np.where(ok,det,1),0); s=P[a]-v0; U=iv*(s*h).sum(1); q=np.cross(s,e1); W=iv*(q@b); t=iv*(e2*q).sum(1)
        hit=bool((ok&(U>=0)&(W>=0)&(U+W<=1)&(t>5e-3)).any()); mine=PM.blocked(*P[a],*b,*B[4:]); bad+=hit!=mine; tot+=hit
    print(f'shadow test: {n} rays, {tot} blocked in the triangle mesh, {bad} disagreements ({100*bad/n:.2f} %)')
print(what,f'{time.time()-T0:.0f}s')
