"""Independent element conversion: pip install rebound numpy; pass initial JSON.
Generate it with cargo run --release -p p9-2022-uranus-tilt --example migration -- --initial.
No author code is used.
"""
import rebound,numpy as np,json,sys
raw=[[.0009548,5.2035,.0485,.02275,1.7543,.2427],[.00028588,9.5407,.05497,.04342,1.9827,1.612],[4.366e-5,19.19,.04723,.0135,1.292,2.9834],[5.151e-5,30.075,.0087,.0309,2.3,.7728],[3e-5,40,.5,np.deg2rad(20),.017,4.311]]
def build(inc):
 s=rebound.Simulation();s.G=2.959122082855911e-4;s.add(m=1)
 for r,i in zip(raw,inc):s.add(m=r[0],a=r[1],e=r[2],inc=i,Omega=r[4],omega=r[5]-r[4],M=0)
 return s
s=build([r[3] for r in raw]);mom=np.array([p.m*np.cross(p.xyz,p.vxyz) for p in s.particles[1:]]);l=mom.sum(axis=0);l/=np.linalg.norm(l)
incs=np.arccos(mom@l/np.linalg.norm(mom,axis=1));s=build(incs)
actual=np.array([[p.m,*p.xyz,*p.vxyz] for p in s.particles[1:]])
rust=np.array(json.load(open(sys.argv[1])))
print(json.dumps({'rebound_version':rebound.__version__,'position_max_abs_au':float(np.max(abs(actual[:,1:4]-rust[:,1:4]))),'velocity_max_abs_au_day':float(np.max(abs(actual[:,4:]-rust[:,4:]))),'initial_inclinations_rad':incs.tolist()},indent=2))
np.testing.assert_allclose(actual,rust,atol=2e-14,rtol=1e-12)
