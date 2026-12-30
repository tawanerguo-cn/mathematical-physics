"""Attach real numerators to the dlog ray action."""
from v20jetdbl_stage import *
from v20rayform import Set,Reduction,coefficients
from v20jetdbl import cap
from time import perf_counter
import json
def initial_table(T,id0,L):
    fs=factors()
    K=Set(L.D)
    idx=[K.lookup[fkey(g)]for g in fs]
    tab={}
    for (key,e,i),v in T.items():
        if id0!=key:continue
        a=[0]*len(K.keys)
        for j,m in zip(idx,e+(-5,-1)):a[j]+=m
        k=tuple(a)
        if k not in tab:tab[k]=Mat(cap,3)
        for l,p in enumerate(v.coeffs()):tab[k][l,i]+=p
    return tab
def multiply(X,Y):
    return [sy.expand(sum(X[i-j]*Y[j] for j in range(i+1)))for i in range(len(X))]
def evaluate(T,id0,tab,Z,verbose=False):
    W=initial_table(T,id0,tab[0]);t0=perf_counter()
    for i,L in enumerate(tab):
        R=Reduction(L,Z.N)
        W=R.integrate(W,verbose=verbose)
        if verbose:print(i,len(W),round(perf_counter()-t0,2),flush=True)
        R.frac.cache_clear();R.red.cache_clear();R.ends.cache_clear()
    assert list(W)==[()]
    H=coefficients(W[()],tab[-1].out,Z,Z.N)
    print('numeric',id0,[str(x.evalf(10)if x else 0)for x in H],flush=True)
    return H

if __name__=='__main__':
    t0=perf_counter();Z=Seven()
    print('seven',perf_counter()-t0,flush=True)
    stages0=layers(Z);T,cnt=projected(read())
    print('start',perf_counter()-t0,flush=True)
    V=evaluate(T,(1,(),4),stages0,Z,True)
    print('full',V,flush=True)

