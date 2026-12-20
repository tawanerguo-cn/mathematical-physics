"""Local test of last-ray descent, using regularized sectors for RV(11)."""
from v20stage import *
from v20rmvglobal_reduce import physical,read,names
from v20rfguard import guard
import json,sys
from v20last import euler
@lru_cache(None)
def data():
    return read('short'),read('descent')
def setup(i,path=None,projective=None):
    T,W=data();r=T[i]
    p=W.get(str(i),r['plan'])if projective is None else projective
    assert p['method']=='full'
    A=physical(*[tuple(r[t])for t in ('N','I','R','B')],p['fix'],p['pivot'],p['choice'])
    D={}
    for poly,rate in A['slope']+[(q,0)for q in A['plain']]:
        B=ring().from_dict({tuple(map(int,e))+(0,0,0):int(c)for e,c in poly.terms()})
        add(D,B,eye(1),rate)
    order=tuple(names.index(k)for k in (path or p['path']))
    return order,D
@lru_cache(None)
def mz(N):return MZV(N)
def exact_setup(i,N=5,path=None,projective=None,verbose=False,drop=()):
    order,D=setup(i,path,projective)
    Z=mz(N);C=Z.base
    S=[]
    for j in range(len(order)):
        if verbose:print('stage',j,'rank',C.nrows(),[str(pp(f))for f in D if deg(f)[order[j]]],flush=True)
        L=Stage(D,order[j:]);S.append(L)
        if verbose:print('ranks',L.n,L.s,L.r0,L.r1,L.flags,flush=True)
        if j+1==len(order):break
        D,C=L.advance(C,Z,order[j]in drop)
    return Z,L,C,S
def transport(Z,L,C,N):
    E=euler(N)
    F=E.lift(C,Z)
    Y=[None]*L.s
    flag={Q(0):0,**{Q(-c):i+1 for i,c in L.flags[0]}}
    if set(flag)=={0,1,-1}:
        M={int(a):L.M[i] for a,i in flag.items()}
        G,U=E.path(F,M)
        analytic=not (M[1]*G)
        H,W=E.path(G,{**M,0:-L.right},True)
        for a,i in flag.items():
            Y[i]=U[int(a)]-W[0]+(W[int(a)]if a else zero(L.n,E.r))
    else:
        assert set(flag)=={0,-1,Q(-1,2)}
        q=flag[Q(-1,2)]
        H,W=E.path(F,{0:L.left,1:-L.right,-1:L.M[q]})
        Y[0]=W[0]-W[1];Y[flag[-1]]=-W[1];Y[q]=W[-1]-W[1]
        analytic=True
    Y[0]+=L.D0*F
    u=L.D1*H
    V=join(*[t-u for t in Y],*([L.P1*H]if L.r1 else []))
    print('analytic',analytic,'dims',V.nrows(),V.ncols(),flush=True)
    for k,w in enumerate(E.basis):
        if w in Z.basis:continue
        W=columns(V,[k])
        if W:print(k,w,[(l,str(z[0]))for l,z in enumerate(W.tolist())if z[0]][:10],flush=True)
    return E,V
if __name__=='__main__':
    guard(800)
    for s in sys.argv[1:]:
        i,N=map(int,s.split(','))
        Z,L,C,S=exact_setup(i,N,verbose=True)
        transport(Z,L,C,N)
