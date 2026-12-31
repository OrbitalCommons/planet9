#!/usr/bin/env python3
"""Full AGAMA potential; author-linked coefficients plus Bougakov Sec.2 changes.
Output is independently calculated trajectories + Cartesian force derivatives,
not the paper's tabulated results. Rust rotates tensors and computes statistics.
Requires pinned AGAMA f302756, numpy. OMP_NUM_THREADS must be <=6.
"""
import argparse, json, os
os.environ.setdefault('OMP_NUM_THREADS','6')
import numpy as np
import agama
import khalil_potential as k
from pathlib import Path

p=argparse.ArgumentParser();p.add_argument('--out',required=True);p.add_argument('--refine',type=int,default=1);p.add_argument('--samples',type=int,default=32);p.add_argument('--accuracy',type=float,default=1e-10)
a=p.parse_args()
k.GRID_REFINEMENT=a.refine
# Constant strengths throughout integration, unlike the example's artificial
# growth used only for its stellar distribution-function reconstruction.
steady=np.array([[0.,1.,1.],[1.,1.,1.]])
# The paper explicitly uses CylSpline for disks and Multipole for spheroids.
disks=agama.Density(k.stellar_disk_params,k.gas_disk_params)
spheroids=agama.Density(k.bulge_params,k.DM_halo_params)
axi=agama.Potential(
 agama.Potential(type='CylSpline',density=disks,Rmin=.01,Rmax=100.,zmin=.01,zmax=30.,gridSizeR=60*a.refine,gridSizeZ=60*a.refine,mmax=0),
 agama.Potential(type='Multipole',density=spheroids,lmax=12,gridSizeR=80*a.refine,rmin=.001,rmax=1000.))
bar=k.get_bar_potential(axi,steady,k.mpars,k.R_max,k.phi_bar,k.Omegab,k.modes,k.ksi)
# Only paper-stated changes: scale height .260, density truncated at |z|=.130,
# outer cuts 12.75 and 11.6 kpc. Retain linked-code inner cuts and widths.
arm2=k.get_spiral_potential(steady,2,k.A_2,k.Omegas_2,k.pitch_angle_2,k.phi0_2,k.R0,k.R_cutoff_arms_2,12.75,.130,k.width_R_inner_2,k.width_R_outer_2,.260)
arm3=k.get_spiral_potential(steady,3,k.A_3,k.Omegas_3,k.pitch_angle_3,k.phi0_3,k.R0,k.R_cutoff_arms_3,11.6,.130,k.width_R_inner_3,k.width_R_outer_3,.260)
full=agama.Potential(axi,bar,arm2,arm3)
time_unit_myr=agama.getUnits()['time']
# Eq.22 is cylindrical (v_R,v_phi,v_z); +x Sun in the linked code means
# v_x=v_R=-11.1. No erroneous extra x reflection of a cylindrical component.
nominal=np.array([8.275,0.,.0208,-11.1,250.2,7.25])
def run(potential,ic):
 t,xv=agama.orbit(potential=potential,ic=ic,time=-1000/time_unit_myr,trajsize=1001,accuracy=a.accuracy,dtype=float,separateTime=True,verbose=False)
 h=-potential.eval(xv[:,:3],der=True,t=t)
 return dict(times_myr=(t*time_unit_myr).tolist(),positions_kpc=xv[:,:3].tolist(),hessian=h.tolist())
print('Plane density +x/-x',full.density([[8.275,0,0],[-8.275,0,0]])/1e9,flush=True)
print('Components', [v.density([[8.275,0,0],[-8.275,0,0]])/1e9 for v in [axi,bar,arm2,arm3]],flush=True)
print('Potential built; integrating nominal',flush=True)
result=dict(agama_commit='f302756b8af2b763db58e278e30478517dc8eea3',time_unit_myr=time_unit_myr,agama_g=agama.G,refine=a.refine,accuracy=a.accuracy,initial=nominal.tolist(),density_plane=float(full.density([8.275,0,0])/1e9),density_solar=float(full.density(nominal[:3])/1e9),nominal=run(full,nominal),axisymmetric=run(axi,nominal))
# Sampling represents Eq.20-22 uncertainties, not a fit or the original seed.
rng=np.random.default_rng(20261231)
ics=nominal+rng.normal(size=(a.samples,6))*[.1,0,.01,1.25,3,.6]
result['ensemble']=[]
for i,ic in enumerate(ics):
 orbit=run(full,ic)
 # Save complete tensors only for nominal; compact ensemble statistics are
 # diagnostic, since the paper's million-orbit seed/table isn't available.
 xyz=np.array(orbit['positions_kpc']); raw=np.array(orbit['hessian'])
 H=raw[:,[0,3,5,3,1,4,5,4,2]].reshape(-1,3,3)
 er=xyz/np.linalg.norm(xyz,axis=1)[:,None]
 ep=np.column_stack((-xyz[:,1],xyz[:,0],np.zeros(len(xyz))));ep/=np.linalg.norm(ep,axis=1)[:,None]
 ez=np.cross(er,ep);B=np.stack((er,ep,ez),axis=2)
 T=np.einsum('nji,njk,nkl->nil',B,H,B)
 g=T[:,2,2]; rat=np.stack((T[:,0,0],T[:,1,1],T[:,0,1],T[:,0,2],T[:,1,2]),axis=1)/g[:,None]
 result['ensemble'].append(dict(g3_range=[float(g.min()),float(g.max())],ratios_max=np.max(np.abs(rat),axis=0).tolist()))
 if (i+1)%8==0: print('Sample',i+1,flush=True)
Path(a.out).write_text(json.dumps(result,separators=(',',':'))+'\n')
print('Density solar/plane',result['density_solar'],result['density_plane'],'wrote',a.out,flush=True)
