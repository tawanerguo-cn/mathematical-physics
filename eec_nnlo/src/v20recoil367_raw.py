"""Signed endpoint reduction for the (5,7,12,14,15,15) quartet."""
from v20rb14_s12 import *
from v20rb14_six import shell6
from collections import Counter
import json
@cache
def shell(i,powers,d0,active):
    if active and d0>=0:
        return shell6(i,*powers,d0)
    # Keep the free source Y of mask 6 or differentiate it at the lower endpoint.
    R=Ring.get(tuple('adzEywWULqOJ'))
    a,d,z,E,Y,w,W,U,L0,q,O,J=R.gens()
    x=1-L0
    A=O+w*(U+a)+W*d
    D=1+w*(U+Y)+W*z
    J0=J*(1-E)
    K=(w*a+W*d)*(L0+w*(U+Y))+W*z*(A-x)+x*w*W*J*((U+a-d)*(U+Y-z)*(1-E)-U*(U+Y))
    if not active:K+=w*Y*(O+w*U-x)+x*w*W*J*U*Y
    if i<2:
        vec=[(1,0,1,1,0,q*(D if i==0 else A))]
    else:
        u,v,sgn=(w,W,1)if i==2 else(W,w,-1)
        if d0>=0:
            vec=[(0,0,0,0,1,u),(0,0,1,0,1,v*q*J0),
                (1,1,1,0,0,-u*(A-q+sgn*v*q*(U+a-d)*J0)*(D-q+sgn*v*q*(U+Y-z)*J0))]
        else:
            vec=[(0,0,0,0,1,u),(0,0,1,0,-1,v*q),
                (1,1,1,0,0,-u*((A-q)*(D-q)+sgn*v*q*J*((U+a-d)*(D-q)+(U+Y-z)*(A-q))))]
    limits=(*powers[:3],max(0,d0))+(()if active else (powers[3],))
    def cut(M):return R.from_dict({k:v for k,v in M.terms()if all(j<=g for j,g in zip(k,limits))})
    K=cut(K)
    out=[]
    for j,al,ext,inv,hp,poly in vec:
        p=cut(poly)
        for n in range(sum(limits)+1):
            if not p:break
            for m,v in p.terms():
                if tuple(m[:3])!=powers[:3]or (not active and m[4]!=powers[3]):continue
                l,py,pw,pW,pU,pL,pq,b,c=map(int,m[3:])
                cf=v*(-1)**(n+sum(powers)+l)*prod(factorial(q)for q in limits)
                cf/=factorial(n)*factorial(max(0,d0)-l)
                dd=(d0+c-b)if d0>=0 else c
                out.append((j+n,al,ext,inv,hp,py if active else 0,pw,pW,pU,pL,pq,l,dd if d0>=0 else (dd,b),cf))
            p=cut(p*K)
    return out
@cache
def terms(m):
    m=list(map(int,m))
    for u,v in ((1,4),(2,5),(3,6)):m[u],m[v]=m[v],m[u]
    k,=[k for k,a in enumerate((3,6,8,9))if m[a]]
    d0=m[7]-1
    active=m[4]==0
    powers=(m[1],m[2],m[5])+(()if active else (m[4]-1,))
    out=defaultdict(Q)
    for j,al,s,inv,hp,py,pw,pW,pU,pL,pq,ell,cd,fac in shell(k,powers,d0,active):
        p=j+m[0]
        n=pU+py+1+int(active)
        power=(m[0],pL+n-p,pq,al,s,inv)
        a=pw-n;b=pW
        hp=max(0,hp) if d0>=0 else hp
        if d0>=0:
            faces=[(1,0,cd,1)]
        elif hp<0:
            c,i=cd
            faces=[(1,0,c-i,1)]
        else:
            c,i=cd
            faces=[(mode,l,c-mode*(i-l+1),sgn*factorial(i)//factorial(i-l+1))
                for l in range(1,i+2)for mode,sgn in ((0,1),(1,-1))]
        for mode,jj,dd,v in faces:
            subj=(max(0,hp),ell,max(0,d0))
            if not active:
                out[(mode+2,p-jj,pU,a,b,dd,0,jj),power,subj]+=fac*v
            else:
                for z in range(py+1):
                    m0=pU+z
                    for ii in range(1,m0+2):
                        f0=v*(-1)**z*comb(py,z)*factorial(m0)//factorial(m0-ii+1)
                        out[(mode+2,p-jj-ii,pU+py+1-ii,a,b,dd,ii,jj),power,subj]-=fac*f0
                        if ii==m0+1:
                            out[(mode,p-jj-ii,py-z,a,b,dd,ii,jj),power,subj]+=fac*f0
    return [(k,v)for k,v in out.items()if v]

def table(T):
    out=defaultdict(lambda:defaultdict(Q))
    for idx,e,tr in T:
        assert idx==367
        for c,n,m,p,d in tr:
            for sig,w in terms(tuple(m)):out[sig][idx,colors[c],n]+=w*Q(p,d)
    return {k:{r:v for r,v in t.items()if v}for k,t in out.items()if any(t.values())}
def input367():
    T=data_extra((367,))
    idx,e,tr=T[0]
    tab={(c,n,tuple(m)):Q(p,d)for c,n,m,p,d in tr}
    for (c,n,m),v in tab.items():assert v==tab[0,n,m]*(1,Q(-3,2),Q(1,2))[c]
    return [(idx,e,[v for v in tr if not v[0]])]
def raw(T=None):
    tags,off,j0,T=prepare_raw(input367()if T is None else T,table)
    return tags,off,j0,T
def cached(force=False):
    import gzip
    folder=root/'build/v20recoil367'
    folder.mkdir(exist_ok=True)
    path=folder/'source.json.gz'
    if force or not path.exists():
        tags,off,j0,T=raw()
        with gzip.open(path,'wt',encoding='utf8')as fp:
            json.dump([tags,off,j0,[[k,[[tuple(map(int,p)),str(v)]for p,v in u.terms()]]for k,u in T.items()]],fp)
        return tags,off,j0,T
    with gzip.open(path,'rt',encoding='utf8')as fp:tags,off,j0,T=json.load(fp)
    return tags,off,j0,{tuple(k):Rr.from_dict({tuple(p):Q(v)for p,v in u})for k,u in T}
if __name__=='__main__':
    tags,off,j0,T=cached(True)
    print('raw',tags,off,j0,len(T))
    for c in range(4):
        L=[q for q in T if q[0]==c]
        print(c,len(L),sum(len(T[q])for q in L),[(min(t),max(t))for t in zip(*L)])
