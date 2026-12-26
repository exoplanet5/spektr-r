"""Step 1. Photometry and viewing geometry of both nights -> data/lc_night1.npz, data/lc_night2.npz.
Night 2 uses mag_corrected (neighbours removed) with its errors x 1.4; the passage of a G = 12.95 star (t = 140-340 s) and cloudy frames (< 600 zero-point stars) are masked.
"""
import os
OUT = os.environ.get("SEARCH_DIR", "data/search"); os.makedirs(OUT, exist_ok=True)
# cache both nights' photometry + geometry once (the propagation is the slow part)
import sys; sys.path.insert(0,'src')
import numpy as np, math, pandas as pd, tumble as TB, dyn, force, obs, astropy.units as u
from astropy.time import Time
D1=TB.load_photometry(); per=np.load('data/lc_periods.npz')
np.savez('data/lc_night1.npz',t=D1['t'],flux=D1['flux'],err=D1['err'],good=D1['good'],mask=per['mask'],S=D1['S'],O=D1['O'],dist=D1['dist'],texp=20.0)
d=pd.read_csv('photometry/20261225/measurements.csv'); p=pd.read_csv('photometry/20261225/phase_fold.csv')
N=np.load('data/fit_novdec.npz'); tt=Time(d.jd_mid.values,format='jd',scale='utc')
y=force.prop_both(float(N['jd0']),N['p'][0,:6],tt.tt.jd,N['p'][0,6:9],nmax=4)
q,_=obs.site_location('P13').get_gcrs_posvel(tt)
ro=q.xyz.to_value(u.km).T-y[:,:3]; rs=dyn.sun_geo(tt.tt.jd)[0].T-y[:,:3]
dist=np.linalg.norm(ro,axis=1); t=(d.jd_mid.values-d.jd_mid.values[0])*86400-(dist-dist[0])/299792.458
m=p.mag_corrected.values; e=p.mag_corrected_err.values
k=math.pi*(dist*1e3)**2*10**(0.4*TB.MAG_SUN)*(np.linalg.norm(rs,axis=1)/149597870.7)**2
flux=10**(-0.4*m)*k; err=np.hypot(flux*e*0.921,0.02*flux)
err=np.hypot(flux*e*0.921*1.4,0.02*flux)
good=(p.use_fit==True).values&np.isfinite(flux)&np.isfinite(err)&~((t>140)&(t<340))&(d.nstars_zp.values>=600)
np.savez('data/lc_night2.npz',t=t,flux=flux,err=err,good=good,S=rs/np.linalg.norm(rs,axis=1)[:,None],O=ro/dist[:,None],dist=dist,texp=8.0)
print('cached',good.sum(),'flux range m2',np.nanpercentile(flux[good],[1,50,99]))
