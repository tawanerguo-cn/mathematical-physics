"""Positive substitutions t_i -> t_i*(1+t_j) for challenging common-mass supports."""
from v20rhard_fast import *
def substitute(D,S,steps):
    g=ring().gens();hold=list(g);jac=ring().constant(1)
    for i,j in steps:
        hold[i]=hold[i]*(1+hold[j]);jac*=1+hold[j]
    U={};parts=[]
    for k in Set(D).keys:
        f=pp(k).compose(*hold);parts.append(f)
        expand(U,f,identity(1),int(D[k][0,0]))
    expand(U,jac,sparse(1))
    K=Set(U);J=K.product([(jac,1)]);M=[K.product([(f,1)])for f in parts]
    out={}
    for c,E in S.items():
        A=defaultdict(Poly)
        for powers,v in E.items():
            w=J
            for x,h in zip(M,powers):
                if h:w=mul(w,power(x,h))
            A[w[1]]+=v*w[0]
        out[c]={k:q for k,q in A.items()if q}
    return {k:exact(v)for k,v in U.items()},out
def routes0(D,active):
    L=list(active[2:]);best=[]
    for i,j in permutations(L,2):
        d,_=substitute(D,{},((i,j),))
        v,_=fullorder(frozenset(k for k in d if len(k)>1),active,True,18,6)
        if v and not v[0]:best.append((v[1],(i,j),v[3],v[2]))
    return sorted(best)
if __name__=='__main__':
    for k in (288,525,612,605,607):
        o=orbits()[k];e=o['members'][k][0];gauge=o['gauge']
        P=max(o['modes'],key=lambda w:w['cost'])['P']
        O=Folded(e,P,gauge)if P else Ordinary(e,gauge)
        print(k,P,routes0(O.D,O.active)[:4],flush=True)
        cacheclear()
