"""Independent IAS15 prefix check; pass the Rust example --initial JSON.
Requires rebound and numpy. Does not use the authors' scripts.
"""
import json, numpy as np, rebound, time, sys
rows=np.array(json.load(open(sys.argv[1])))
s=rebound.Simulation();s.G=2.959122082855911e-4;s.add(m=1)
for r in rows:s.add(m=r[0],x=r[1],y=r[2],z=r[3],vx=r[4],vy=r[5],vz=r[6])
s.move_to_com();s.integrator='ias15';tau=4e7*365.25
# Independent relative velocity forcing with momentum-conserving common reaction.
def force(pointer):
 sim=pointer.contents;ps=sim.particles
 interior=sum(p.m for p in ps[:5]);v=sum((p.m*np.array(p.vxyz) for p in ps[:5]),np.zeros(3))/interior
 acceleration=(np.array(ps[5].vxyz)-v)/(2*tau)
 reaction=ps[5].m/(interior+ps[5].m)*acceleration
 for p in ps:p.ax-=reaction[0];p.ay-=reaction[1];p.az-=reaction[2]
 ps[5].ax+=acceleration[0];ps[5].ay+=acceleration[1];ps[5].az+=acceleration[2]
s.additional_forces=force;s.force_is_velocity_dependent=1
start=time.monotonic();s.integrate(10000*365.25)
o=s.orbits()
print(json.dumps({'years':10000,'a9_au':o[4].a,'a_uranus_au':o[2].a,'a_neptune_au':o[3].a,'e_uranus':o[2].e,'inclination_uranus_deg':np.degrees(o[2].inc),'seconds':time.monotonic()-start,'rebound_version':rebound.__version__},indent=2))
