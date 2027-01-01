"""Archive a fixed sample of real ZTF exposure intersections; never raw images.

Requires numpy and astropy. Run with --cache /tmp/p9-stacking-cache; raw
query responses stay there, outside the repository. No survey outcome is
used to tune the depth calculation. See README.md for limitations.
"""
from pathlib import Path
import argparse, csv, hashlib, json, struct, time, urllib.parse, urllib.request
import astropy
import requests
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from astropy.table import Table
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
ROOT=Path(__file__).resolve().parents[3]
DATA=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--cache', type=Path, required=True, help='raw query cache outside repository')
args=parser.parse_args()
OUT=args.cache.resolve()
if OUT.is_relative_to(ROOT): raise ValueError('keep raw queries outside the repository')
OUT.mkdir(parents=True,exist_ok=True)
physical=(ROOT/'crates/p9-core/data/bb21/inputs.bin').read_bytes()
records=np.frombuffer(physical,dtype=np.dtype([('v','<f4',(9,)),('prior','u1')]))
POPULATION_URL='https://data.caltech.edu/records/8fjad-x7y61/files/reference_population.csv?download=1'
POPULATION_SHA='050b68182ecbf7fd76f280d8cc43c0683d207499aba1488a68092b834420a422'
with requests.get(POPULATION_URL,timeout=120,stream=True) as response:
    response.raise_for_status()
    buffer=bytearray()
    for chunk in response.iter_content(65536):
        buffer.extend(chunk)
        if len(buffer)>20_000_000: raise ValueError('population response exceeds size bound')
    raw_population=bytes(buffer)
assert hashlib.sha256(raw_population).hexdigest()==POPULATION_SHA
survivors=[]
for idx,row in enumerate(csv.DictReader(x for x in raw_population.decode().splitlines() if not x.startswith('#'))):
    row={k.strip():v.strip() for k,v in row.items()}
    values=[float(row[k]) for k in ['mass','a','e','inc','varpi','Omega','M','rad','albedo']]
    assert struct.pack('<9fB',*values,int(row['ZTF']))==physical[37*idx:37*(idx+1)]
    assert all(row[k] in ('0','1') for k in ['ZTF','DES','PS1'])
    if not any(int(row[k]) for k in ['ZTF','DES','PS1']): survivors.append(idx)
assert idx+1==100000
survivors=np.array(survivors)
IDS=sorted(np.random.default_rng(20250929).choice(survivors,64,replace=False).tolist())
T0,T1=2458197.5,2460370.5
COLUMNS='obsjd,fid,maglimit,crpix1,crpix2,crval1,crval2,cd11,cd12,cd21,cd22,pid'
EPS=np.deg2rad(23.439291111)

def geometry(idx,jd):
    m,a,e,inc,varpi,node,M0,r,albedo=records[idx]['v'].astype(float)
    tt=Time(jd,format='jd',scale='utc')
    M=np.deg2rad(M0)+np.sqrt(2.959122082855911e-4/a**3)*(tt.tdb.jd-2458270.)
    E=M.copy()
    for _ in range(30):
        d=(E-e*np.sin(E)-M)/(1-e*np.cos(E)); E-=d
        if np.max(np.abs(d))<1e-12: break
    x=a*(np.cos(E)-e); y=a*np.sqrt(1-e*e)*np.sin(E)
    w,n,i=np.deg2rad([varpi-node,node,inc]); cw,sw,cn,sn,ci,si=np.cos(w),np.sin(w),np.cos(n),np.sin(n),np.cos(i),np.sin(i)
    xyz=np.stack(((cn*cw-sn*sw*ci)*x+(-cn*sw-sn*cw*ci)*y,(sn*cw+cn*sw*ci)*x+(-sn*sw+cn*cw*ci)*y,sw*si*x+cw*si*y),axis=1)
    eq=xyz.copy(); eq[:,1]=np.cos(EPS)*xyz[:,1]-np.sin(EPS)*xyz[:,2];eq[:,2]=np.sin(EPS)*xyz[:,1]+np.cos(EPS)*xyz[:,2]
    earth=(get_body_barycentric('earth',tt)-get_body_barycentric('sun',tt)).xyz.to_value('au').T
    geo=eq-earth; delta=np.linalg.norm(geo,axis=1)
    return np.arctan2(geo[:,1],geo[:,0]),np.arcsin(geo[:,2]/delta),earth

def run(idx):
    done=OUT/f'{idx}.json'
    if done.exists():
        info=json.loads(done.read_text())
        assert hashlib.sha256((OUT/f'{idx}.tbl').read_bytes()).hexdigest()==info['query_sha256']
        assert hashlib.sha256((OUT/f'{idx}.bin').read_bytes()).hexdigest()==info['derived_sha256']
        return info
    start=time.time()
    ra,dec,_=geometry(idx,np.linspace(T0,T1,400)); rau=np.unwrap(ra)
    center_ra=np.rad2deg((rau.min()+rau.max())/2)%360; center_dec=np.rad2deg((dec.min()+dec.max())/2)
    size=max(float(np.rad2deg(np.ptp(rau))),float(np.rad2deg(np.ptp(dec))))+1.0
    params={'POS':f'{center_ra:.8f},{center_dec:.8f}','SIZE':f'{size:.8f}','WHERE':f'obsjd >= {T0} AND obsjd < {T1} AND fid in (1,2) AND infobits < 33554432','COLUMNS':COLUMNS}
    url='https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?'+urllib.parse.urlencode(params)
    rawpath=OUT/f'{idx}.tbl'
    if rawpath.exists(): raw=rawpath.read_bytes()
    else:
        for attempt in range(3):
            try:
                with urllib.request.urlopen(url,timeout=150) as r: raw=r.read(30_000_001)
                if len(raw)>30_000_000: raise ValueError('response exceeds bounded probe size')
                rawpath.write_bytes(raw); break
            except Exception:
                if attempt==2: raise
                time.sleep(2)
    tab=Table.read(raw.decode(),format='ascii.ipac')
    jd=np.asarray(tab['obsjd'],float)
    if len(jd):
        ra,dec,earth=geometry(idx,jd)
        jd_tdb=Time(jd,format='jd',scale='utc').tdb.jd
        crval1=np.deg2rad(np.asarray(tab['crval1'],float)); crval2=np.deg2rad(np.asarray(tab['crval2'],float))
        dr=ra-crval1; den=np.sin(dec)*np.sin(crval2)+np.cos(dec)*np.cos(crval2)*np.cos(dr)
        xi=np.rad2deg(np.cos(dec)*np.sin(dr)/den)
        eta=np.rad2deg((np.sin(dec)*np.cos(crval2)-np.cos(dec)*np.sin(crval2)*np.cos(dr))/den)
        a,b,c,d=[np.asarray(tab[k],float) for k in ['cd11','cd12','cd21','cd22']]; det=a*d-b*c
        px=(d*xi-b*eta)/det+np.asarray(tab['crpix1'],float)
        py=(-c*xi+a*eta)/det+np.asarray(tab['crpix2'],float)
        keep=(den>0)&(px>=.5)&(px<=3072.5)&(py>=.5)&(py<=3080.5)
        mag=np.asarray(tab['maglimit'],float); keep &= np.isfinite(mag)&(mag>10)&(mag<30)
    else: keep=np.array([],dtype=bool)
    blob=bytearray(); ids=set()
    for j in np.flatnonzero(keep):
        row=tab[j]; pid=int(row['pid'])
        if pid in ids: continue
        ids.add(pid)
        vals=[float(row[k]) for k in ['maglimit','crpix1','crpix2','crval1','crval2','cd11','cd12','cd21','cd22']]+earth[j].tolist()
        blob.extend(struct.pack('<dQ12fB',float(jd_tdb[j]),pid,*vals,int(row['fid'])))
    (OUT/f'{idx}.bin').write_bytes(blob)
    info={'row':idx,'url':url,'query_sha256':hashlib.sha256(raw).hexdigest(),'queried':len(tab),'intersections':len(ids),'bytes':len(blob),'derived_sha256':hashlib.sha256(blob).hexdigest(),'seconds':time.time()-start,'ra_deg':center_ra,'dec_deg':center_dec}
    done.write_text(json.dumps(info,indent=2)+'\n'); print(json.dumps(info),flush=True)
    return info

if __name__=='__main__':
    with ThreadPoolExecutor(max_workers=2) as pool: results=list(pool.map(run,IDS))
    blob=bytearray(); rows=[]
    for info in results:
        part=(OUT/f"{info['row']}.bin").read_bytes()
        assert len(part)==65*info['intersections']
        rows.append({'index':info['row'],'offset':len(blob),'count':info['intersections']})
        blob.extend(part)
    assert len(blob)<9_000_000, 'derived archive exceeds budget; do not silently subsample'
    (DATA/'exposures.bin').write_bytes(blob)
    sample={'seed':20250929,'population':100000,'prior_survivors':len(survivors),'rows':rows}
    (DATA/'sample.json').write_text(json.dumps(sample,indent=2)+'\n')
    source={'paper':'https://arxiv.org/html/2509.25428v1','population_url':POPULATION_URL,
        'population_sha256':POPULATION_SHA,'physical_inputs_sha256':hashlib.sha256(physical).hexdigest(),
        'exposures_sha256':hashlib.sha256(blob).hexdigest(),'numpy_version':np.__version__,
        'astropy_version':astropy.__version__,'query_epoch_scale':'UTC',
        'stored_epoch_scale':'TDB','observer':'astropy builtin ERFA, Earth minus Sun, equatorial AU',
        'selection':'seeded uniform sample without replacement from published prior survivors; prior flags are not new reproductions',
        'record_format':'<dQ12fB (65 bytes): JD_TDB, pid, maglimit, crpix1,crpix2,crval1,crval2,cd11,cd12,cd21,cd22,earth_xyz_equatorial_au,fid',
        'quality':'fid 1/2; infobits <33554432; finite 10<maglimit<30; TAN chip intersections; unique pid',
        'limitations':'science-image depths, not paper difference-image pixel MAD; geometric Keplerian positions, no light time/aberration/TPV; G=0.15 assumed',
        'queries':[{k:v for k,v in r.items() if k!='seconds'} for r in results]}
    (DATA/'source.json').write_text(json.dumps(source,indent=2)+'\n')
    print('DONE',len(results),'bytes',len(blob))
