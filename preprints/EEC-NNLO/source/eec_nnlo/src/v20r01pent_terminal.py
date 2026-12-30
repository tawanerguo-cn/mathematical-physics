"""Only residues and endpoint projectors are needed on the last axis."""
from types import SimpleNamespace
from v20stage import ring,fkey,deg,split,zero,projector

def make_terminal(D,j):
    x=fkey(ring().gens()[j])
    keys=[x]+sorted(k for k in D if deg(k)[j] and k!=x)
    assert all(deg(k)[j]==1 for k in keys)
    n=next(iter(D.values())).nrows()
    L=SimpleNamespace(D=D,j=j,n=n,keys=keys,s=len(keys))
    L.F=[split(k,j)for k in keys]
    L.M=[D[k]if k in D else zero(n)for k in keys]
    L.left=L.M[0];L.right=sum(L.M,zero(n))
    L.P0,L.D0,L.r0=projector(L.left)
    L.P1,L.D1,L.r1=projector(L.right)
    return L
