#!/usr/bin/env python3
"""Independent NumPy photometry/propagation check against the Rust example.

Usage: python3 check.py /tmp/stacking-results.json
Reads the compact fixture; never fetches data or fits a parameter.
"""
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
physical=np.frombuffer((ROOT/'crates/p9-core/data/bb21/inputs.bin').read_bytes(),
                      dtype=np.dtype([('v','<f4',(9,)),('prior','u1')]))
sample=json.loads((HERE/'sample.json').read_text())
blob=(HERE/'exposures.bin').read_bytes()
actual=json.loads(Path(sys.argv[1]).read_text())
by_index={r['input_row']:r for r in actual['rows']}
dtype=np.dtype([('jd','<f8'),('pid','<u8'),('v','<f4',(12,)),('filter','u1')])
checks=[]
for s in sample['rows']:
    row=s['index']; n=s['count']
    expected=by_index[row]
    if n==0:
        assert expected['snr']==0 and expected['h10'] is None
        continue
    obs=np.frombuffer(blob,dtype=dtype,count=n,offset=s['offset'])
    _,a,e,inc,varpi,node,M0,radius,albedo=physical[row]['v'].astype(float)
    mean=np.deg2rad(M0)+np.sqrt(2.959122082855911e-4/a**3)*(obs['jd']-2458270.)
    anomaly=mean.copy()
    for _ in range(40):
        step=(anomaly-e*np.sin(anomaly)-mean)/(1-e*np.cos(anomaly))
        anomaly-=step
        if np.max(np.abs(step))<1e-13: break
    assert np.max(np.abs(anomaly-e*np.sin(anomaly)-mean))<1e-12
    x=a*(np.cos(anomaly)-e); y=a*np.sqrt(1-e**2)*np.sin(anomaly)
    w,nod,i=np.deg2rad([varpi-node,node,inc])
    cw,sw,co,so,ci,si=np.cos(w),np.sin(w),np.cos(nod),np.sin(nod),np.cos(i),np.sin(i)
    ecl=np.array([(co*cw-so*sw*ci)*x+(-co*sw-so*cw*ci)*y,
                  (so*cw+co*sw*ci)*x+(-so*sw+co*cw*ci)*y,sw*si*x+cw*si*y]).T
    eps=np.deg2rad(23.439291111)
    rot=np.array([[1,0,0],[0,np.cos(eps),-np.sin(eps)],[0,np.sin(eps),np.cos(eps)]])
    helio=ecl@rot.T; earth=obs['v'][:,9:12].astype(float); geo=helio-earth
    r=np.linalg.norm(helio,axis=1); delta=np.linalg.norm(geo,axis=1)
    alpha=np.arccos(np.clip((r*r+delta*delta-np.sum(earth*earth,axis=1))/(2*r*delta),-1,1))
    phi=.85*np.exp(-3.332*np.tan(alpha/2)**.631)+.15*np.exp(-1.862*np.tan(alpha/2)**1.218)
    h=5*np.log10(1329/(2*6378.1*radius*np.sqrt(albedo)))
    v=h+5*np.log10(r*delta)-2.5*np.log10(phi)
    band=v-np.where(obs['filter']==1,-.37,.24)
    snr=float(np.sqrt(np.sum(25*10**(.8*(obs['v'][:,0].astype(float)-band)))))
    relative=abs(snr/expected['snr']-1)
    assert relative<1e-6,(row,snr,expected['snr'],relative)
    assert abs(h-expected['absolute_v'])<1e-10
    checks.append({'row':row,'snr_numpy':snr,'relative_error':relative})
print(json.dumps({'checked_nonempty_orbits':len(checks),'maximum_relative_snr_error':max(r['relative_error'] for r in checks),'rows':checks},indent=2))
