#!/usr/bin/env python3
"""Derive conditional log-albedo CDFs from Murray (2023), CC-BY-4.0.

Input: https://zenodo.org/records/7796841/files/albedos_murray_2023.csv
No neural-network code is copied or run. See ../data/albedo-source.md.
"""
import argparse
import hashlib
from pathlib import Path
import numpy as np
from scipy.special import ndtr

p = argparse.ArgumentParser()
p.add_argument('catalogue', type=Path)
p.add_argument('--out', type=Path, default=Path(__file__).resolve().parents[1] / 'data/murray_albedo_cdf.csv')
args = p.parse_args()
raw = args.catalogue.read_bytes()
assert hashlib.md5(raw).hexdigest() == 'b9c1707fc81fb6dedc98809ce9e51b2f'
x = np.genfromtxt(args.catalogue, delimiter=',', skip_header=1, usecols=(1, 2, 3, 12, 13))
assert len(x) == 585174, len(x)
# Exactly the support of sample_orbit, with coarse cells fixed before any
# occultation-rate run. Proper elements are used as proxies for the synthetic
# osculating elements; this is not the authors' unavailable MPC orbit sample.
a_edges = [2.1, 2.5, 2.82, 3.3]
e_edges = [0, .1, .2, .35]
i_edges = np.sin(np.deg2rad([0, 5, 15, 30]))
grid = np.linspace(-6, 0, 257)
lines = ['# Murray 2023 DOI 10.5281/zenodo.7796841; CC-BY-4.0; derived Gaussian mixtures',
         '# a-index,e-index,sin-i-index,count,CDF at log10(pV)=-6,-6+6/256,...,0']
count = 0
invalid_in_support = 0
max_low_tail = 0.
max_interpolation_error = 0.
for a in range(3):
 for e in range(3):
  for i in range(3):
   mask = ((x[:,0] >= a_edges[a]) & (x[:,0] < a_edges[a+1]) &
           (x[:,1] >= e_edges[e]) & (x[:,1] < e_edges[e+1]) &
           (x[:,2] >= i_edges[i]) & (x[:,2] < i_edges[i+1]))
   invalid_in_support += int(np.count_nonzero(mask & (x[:,4] <= 0)))
   rows = x[mask & (x[:,4] > 0)]
   assert len(rows) >= 100, (a, e, i, len(rows))
   mu, sigma = rows[:,3], rows[:,4]
   assert np.all(np.isfinite(mu)) and np.all(np.isfinite(sigma)) and np.all(sigma > 0)
   # Intrinsic belt scatter is physical diversity, not error in the mean.
   # Normalize each object's Gaussian to physical pV <= 1 before mixing.
   z_hi = ndtr(-mu/sigma)
   cdf = np.array([(ndtr((q-mu)/sigma)/z_hi).mean() for q in grid])
   max_low_tail = max(max_low_tail, cdf[0])
   assert cdf[0] < 1e-10, cdf[0]
   cdf = (cdf-cdf[0])/(cdf[-1]-cdf[0])
   assert np.all(np.diff(cdf) >= 0)
   mid = (grid[:-1] + grid[1:]) / 2
   exact_mid = np.array([(ndtr((q-mu)/sigma)/z_hi).mean() for q in mid])
   error = float(np.max(np.abs(exact_mid - (cdf[:-1]+cdf[1:])/2)))
   max_interpolation_error = max(max_interpolation_error, error)
   assert error < 0.001, error
   lines.append(','.join(map(str,[a,e,i,len(rows)]))+','+','.join(f'{v:.12g}' for v in cdf))
   count += len(rows)
args.out.write_text('\n'.join(lines)+'\n')
print('source sha256:',hashlib.sha256(raw).hexdigest())
print('excluded nonpositive intrinsic scatter in support:',invalid_in_support)
print('rows in synthetic support:',count,'maximum omitted low tail:',max_low_tail)
print('maximum midpoint CDF interpolation error:', max_interpolation_error)
print('derived sha256:',hashlib.sha256(args.out.read_bytes()).hexdigest())
