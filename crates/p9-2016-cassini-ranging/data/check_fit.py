"""Independent NumPy check: STEP_DAYS [equal_groups|through_2014]."""
from pathlib import Path
import numpy as np,csv,json,time,sys
HERE = Path(__file__).resolve().parent
step=float(sys.argv[1]) if len(sys.argv)>1 else .5
from astropy.time import Time
rows=list(csv.DictReader(open(HERE / '../../p9-core/data/cassini/normal_points.csv')))
times=Time(np.array([float(r['decimal_year_utc']) for r in rows]),format='decimalyear',scale='utc').tdb.jd
y=np.array([float(r['residual_two_way_m']) for r in rows])
g=np.loadtxt(HERE / 'geometry.csv',delimiter=',',skiprows=1)
gm=2.959122082855911e-4;au_m=149597870700.;p9gm=gm*3.0034896e-6*10
nu=np.deg2rad(np.arange(360));a=700.;e=.6;i=np.deg2rad(30);O=np.deg2rad(113);u=nu+np.deg2rad(150);r=a*(1-e*e)/(1+e*np.cos(nu))
p9=r[:,None]*np.array([np.cos(O)*np.cos(u)-np.sin(O)*np.sin(u)*np.cos(i),np.sin(O)*np.cos(u)+np.cos(O)*np.sin(u)*np.cos(i),np.sin(u)*np.sin(i)]).T
# columns: six homogeneous initial-state responses and 360 forced responses
z=np.zeros((2,6,366));z[:,:3,:3]=np.eye(3);z[:,3:6,3:6]=np.eye(3)/365.25

def positions(t):
 k=min(max(int((t-g[0,0])/0.5),0),len(g)-2);f=(t-g[k,0])/0.5
 a=g[k,1:].reshape(2,6);b=g[k+1,1:].reshape(2,6)
 return (2*f**3-3*f**2+1)*a[:,:3]+(f**3-2*f**2+f)*.5*a[:,3:]+(-2*f**3+3*f**2)*b[:,:3]+(f**3-f**2)*.5*b[:,3:]
def rhs(t,z):
 p=positions(t);r=np.linalg.norm(p,axis=1)
 j=gm*(3*p[:,:,None]*p[:,None,:]/r[:,None,None]**5-np.eye(3)[None,:,:]/r[:,None,None]**3)
 out=np.zeros_like(z);out[:,:3,:]=z[:,3:,:];out[:,3:,:]=np.einsum('bij,bjk->bik',j,z[:,:3,:])
 d=p9[None,:,:]-p[:,None,:]
 tide=p9gm*(d/np.linalg.norm(d,axis=2)[:,:,None]**3-p9[None,:,:]/np.linalg.norm(p9,axis=1)[None,:,None]**3)
 out[:,3:,6:]+=tide.transpose(0,2,1)
 return out
start=time.monotonic();t=times[0];features=[];signals=[]
for stop in times:
 while t<stop-1e-9:
  h=min(step,stop-t);k1=rhs(t,z);k2=rhs(t+h/2,z+h*k1/2);k3=rhs(t+h/2,z+h*k2/2);k4=rhs(t+h,z+h*k3);z+=h*(k1+2*k2+2*k3+k4)/6;t+=h
 p=positions(t);los=p[1]-p[0];los/=np.linalg.norm(los)
 project=np.einsum('j,bjk->bk',los,z[:,:3,:])*2*au_m
 features.append(np.r_[-project[0,:6],project[1,:6],1.])
 signals.append(project[1,6:]-project[0,6:])
x=np.array(features);s=np.array(signals)
if len(sys.argv)>2 and sys.argv[2]=="through_2014":
 mask=np.array([float(row["decimal_year_utc"])<=2014.4 for row in rows]);x=x[mask];s=s[mask];y=y[mask];rows=[row for row,m in zip(rows,mask) if m]
if len(sys.argv)>2 and sys.argv[2]=="equal_groups":
 counts={g:sum(row["group"]==g for row in rows) for g in set(row["group"] for row in rows)}
 w=np.array([1/np.sqrt(counts[row["group"]]) for row in rows]);w/=np.sqrt(np.mean(w*w))
 x*=w[:,None];s*=w[:,None];y*=w
x/=np.linalg.norm(x,axis=0)
u_s,sv,vh=np.linalg.svd(x,full_matrices=False);rank=sum(sv>sv[0]*1e-10);basis=u_s[:,:rank]
def project(v):return v-basis@(basis.T@v)
yp=project(y);sp=project(s);rms=np.sqrt(np.mean((yp[:,None]-sp)**2,axis=0))
prefit=np.sqrt(np.mean(s*s,axis=0));post=np.sqrt(np.mean(sp*sp,axis=0))
print(json.dumps({'before_rms_two_way_m':float(np.sqrt(np.mean(yp*yp))),'best_nu_deg':int(np.argmin(rms)),'best_rms_two_way_m':float(rms.min()),'rms_at_118':float(rms[118]),'rank':int(rank),'singular_values':sv.tolist(),'seconds':time.monotonic()-start,'n':len(rows),'curve':rms.tolist(),'prefit_signal_rms':prefit.tolist(),'postfit_signal_rms':post.tolist()},indent=2))
