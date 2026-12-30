"""Independently fixed values for the new components and the reference audit."""
from mpmath import mp
import json
from pathlib import Path
from ab_secondary import moments,distribution
from soft_dual_gpl import evaluate
from eec import C
from abss_series import value
import nlo_ss
from abrr_tree import sums,event,probe
import numpy as np
root=Path(__file__).resolve().parents[1]
mp.dps=35
M=moments()
assert abs(float(M[0]['subtotal'])+31.668096084079664)<1e-13
assert abs(C('0.5',part='ab_secondary')+mp.mpf('76.53970596165274344070709253'))<mp.mpf('1e-24')
assert abs(value('.95',16,'tree')-nlo_ss.components('.95')[0])<mp.mpf('1e-23')
D=distribution()
assert D['back'][2]==-1 and D['small'][2]*480==49
v=evaluate('.5',14)[0]
assert abs(v+mp.mpf('0.1491203504376656022282578961896'))<mp.mpf('1e-26')
p=event(np.random.default_rng(381))
t=sums(p)
r=probe(p,'python')
assert abs((t['P']+t['S'])/(8*(r[2]+r[3]))-1)<1e-12
assert abs(t['X']+sums(p[[0,1,3,2,4]])['X'])<1e-9*abs(t['P'])
print('secondary moments, color, soft audit and tree checks passed')
