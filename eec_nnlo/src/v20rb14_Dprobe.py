"""Probe D and E support with small linearly independent groups of source rows."""
from v20rb14_Drun import *
import sys
def sample(i,amount=18):
    idx,e,s=data_extra((i,))[0]
    c=4 if i==243 else 2
    raw=[r for r in s if r[0]==c]
    take=raw if amount<=0 else raw[:amount]
    return [(idx,e,take)]
def verify(T,n=235):
    st=time.monotonic()
    tab=compileD(T,True)
    print('compiled',time.monotonic()-st,flush=True)
    h0=C('1.043').mid()
    ref=evaluate(collect(T),h0-1,150)
    V=transferD(h0,tab,n,('0.5','M1'),'1e-13',True)
    for k,r in V.items():print(k,r['0.5'].str(14),r['M1'].str(12),ref[k][1].str(12),(r['M1']/ref[k][1]-1).str(10),flush=True)
    print(time.monotonic()-st)
if __name__=='__main__':
    verify(sample(*map(int,sys.argv[1:])))

