"""Decompose all tensor degrees of RV11 E=7 before the angular Taylor expansion."""
import v20rvjet_region as rr
from v20rmv_cut import *
import gc

def generate():
    count=Counter()
    for src in rr.files:
        dat=rr.load(rr.files[src]);scale=Q(*dat.get('multiplier',[1,1]))
        for c,E,M,T in dat['rows']:
            if len(M)!=5:continue
            for h in range(4):
                for I in rr.valid(M,h):
                    if len(I)!=4:continue
                    back=int(rr.cov(M[I[0]],h))
                    N,A,p0=rr.index(tuple(E),tuple(M),h,back)
                    assert N==(0,1,3,7,15)
                    if 7 not in A:continue
                    assert set(A)<={3,5,6,7}and A.count(7)==1
                    count[src,c,A]+=1
                    P=rr.R.from_dict({tuple(map(int,t[3]if len(t)==4 else t[3:]))+(int(t[2]),):Q(t[0],t[1])for t in T})
                    pp=tuple(p0.index(i)for i in range(4))
                    U=P.compose(*rr.reorder(T,pp))
                    if back:U=U.compose(*rr.bases(N))
                    tar=sum(x>>3&1 for x in A)+len(M)-len(I)+1
                    rows=defaultdict(dict)
                    for power,coef in U.terms():
                        k=tar-int(power[2]+power[4]+power[5]+power[10])
                        a=tuple(map(int,power))
                        rows[k][(a[0],a[1],a[3],a[2],a[4],a[5],*(0,)*8,*a[6:])]=coef*scale
                    for j,g in rows.items():yield c,A,j,ctx.from_dict(g)
        del dat;gc.collect()
    print('count',count,flush=True)
def polynomial():
    T=defaultdict(lambda:const(0))
    for c,A,j,B in generate():
        T[c,j]+=B*p**(2-A.count(3))*q**(1-A.count(5))*f**(2-A.count(6))
    return {k:v for k,v in T.items()if v}
def analyze():
    T=polynomial()
    old=numerator()
    at=[const(0),const(0),-p,-q-f,-S]
    for (c,j),A in sorted(T.items()):
        if j<=1:assert old[c,j]==A
        raw=substitute(A,dict(enumerate(at,14)))
        U=substitute(raw,{2:-p-q})
        print(c,j,len(A),len(raw),len(U),'lo',tuple(min(e[l]for e,v in U.terms())for l in range(6))if U else None)
if __name__=='__main__':analyze()
