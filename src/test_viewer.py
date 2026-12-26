"""The page's own integrator against Python.   test_viewer.py tumbling_3d.html
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
# the page's own JS integrator against Python, for the solutions embedded in the page
import sys,re,json,subprocess; import numpy as np, tumble as TB
h=open(sys.argv[1]).read(); D=json.loads(re.search(r'const D=(\{.*?\});\nconst \$',h,re.S).group(1)); js=h[h.index('const unit='):h.index('// ---- WebGL')]
js='const D='+json.dumps(dict(night=[dict(tmax=n['tmax']) for n in D['night']],sol=[dict(att=s['att']) for s in D['sol']]))+';let sol=0,night=0;'+js+';const o=[];for(sol=0;sol<D.sol.length;sol++)for(night=0;night<2;night++)for(let i=0;i<=20;i++)o.push(att(D.night[night].tmax*i/20));console.log(JSON.stringify(o));'
open(OUT+'/chk.js','w').write(js); J=np.array(json.loads(subprocess.check_output(['node',OUT+'/chk.js']))).reshape(-1,3,3); w=[]; j=0
for s in D['sol']:
    for k in range(2):
        a=s['att'][k]; t=np.linspace(0,D['night'][k]['tmax'],21); R=TB.rotate(np.array(a['q0']),np.array(a['w0']),np.array(a['I']),t+15.,.25)@np.array(a['B']).reshape(3,3).T; c=(np.einsum('tij,tij->t',R,J[j:j+21])-1)/2; w.append(np.degrees(np.arccos(np.clip(c,-1,1))).max()); j+=21
print('largest JS-Python attitude difference per solution and night (deg):',np.round(w,4).tolist())
