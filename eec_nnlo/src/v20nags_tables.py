"""Polynomial tables and stable single-line angular functions."""
from v20nags_ring import *
from fractions import Fraction
import numpy as np
from math import lcm
import psutil
def stabilize(p):
    for key,m,d in [('S13',(E-k*y)/2,s*(1-y)), ('S29',(E+y)/2,s+k*y)]:
        v=p[key]
        R=m*m-d
        p[key]=[a*R**2 for a in v]
        p['const']=[b+a*(1/m+R/(3*m**3)) for a,b in zip(v,p['const'])]
    return p
def stpath(gs,z):
    return path(gs,z).with_suffix('.st.gz')
def stable(gs,z):
    start=time.time()
    out={}
    for key,v in stabilize(basis()).items():
        for i,p in enumerate((gpoly if gs else spoly)(v,z)):
            out[key,i]=p
            print(key,i,len(p.n),len(p.d),p.d.factor(),round(time.time()-start,2),psutil.Process().memory_info().rss//10**6,flush=True)
    save(stpath(gs,z),out)
if __name__=='__main__':
    import sys
    for arg in sys.argv[1:]:
        stable(arg.startswith('g'),Fraction(arg[2:] or '1/2'))
