"""Eliminate alpha and collect two-variable rational coefficients of the
five master functions. All denominator clearing is exact in Q[P,f,b]."""
from collections import defaultdict
from functools import lru_cache
import json,gzip,time
from v20r01_front import read,selected,folder,Ctx,save_lines
from v20r01_alpha import alpha
from v20rvjet_rat import poch,P as Poly,Q
from v20r01_source import packed,exps

C=Ctx.get(('P','f','b'))
P,f,B=C.gens()
V=P,1-P,f,1-f,1-P*f,1-P+P*f
zero=C.constant(0)
one=C.constant(1)
U=Poly([1])

def lcm(A,D):
    if A==D:return A
    H=(A//A.gcd(D))*D
    return H/H.leading_coefficient()
def minimum(seq):return tuple(map(min,zip(*seq)))
@lru_cache(16384)
def func(a):
    z=one
    for v,i in zip(V,a):
        assert i>=0
        if i:z*=v**i
    return z
def sub(a,d):return tuple(j-i for j,i in zip(a,d))
def plus(a,d):return tuple(j+i for j,i in zip(a,d))
def poly(K):
    return C.from_dict({(0,0,i):z for i,z in enumerate(K.coeffs())if z})
def join(A,D):
    if not A:return D
    if not D:return A
    a,u,x=A;h,v,y=D
    c=minimum([a,h])
    if u==v:
        q=x*func(sub(a,c))+y*func(sub(h,c))
        return (c,u,q)if q else None
    z=lcm(u,v)
    q=x*func(sub(a,c))*poly(z//u)+y*func(sub(h,c))*poly(z//v)
    return (c,z,q)if q else None
def reduce(Z):
    if not Z:return None
    a,d,F=Z
    a=list(a)
    for i,v in enumerate(V):
        while True:
            q,r=divmod(F,v)
            if r:break
            a[i]+=1;F=q
    return tuple(a),d,F
@lru_cache(4096)
def alphavec(key):
    tab=defaultdict(list)
    for (i,*a),z in alpha(*key).items():
        if z:tab[i].append((tuple(a),z))
    T={}
    for i,L in tab.items():
        e=minimum(a for a,z in L)
        d=U
        for a,z in L:d=lcm(d,z.v)
        v=sum((func(sub(a,e))*poly(z.u*(d//z.v))for a,z in L),zero)
        if v:T[i]=reduce((e,d,v))
    return T
@lru_cache(None)
def weight(a,d,h,n,A):
    # Beta(1-a+b,1-d+b)/(2-a-d+2b)_h,
    # Gamma(-n-A-b), 1/(1+b)_(nmax+A+1).
    return poch(1-a,1)*poch(1-d,1)*poch(-n-A,-1)/poch(2-a-d+h,2)
def group(rows,n,path=None):
    Z=defaultdict(lambda:None)
    for g,i,E,N,I,low in rows:
        A=E.count(3)
        for (c,k,X,Y,m,p,j,h,u,v,w),a,d,t,F in read(g,n,path):
            # cuts() clears all gamma shifts against the same largest order n,
            # including contributions to k<n.
            coef=weight(a,d,t,n,A)/poch(n+A+2,1)
            # Common regular gamma factor Gamma(1+b)^2 Gamma(1-b)/Gamma(1+2b).
            W=poly(coef.u)
            buckets=defaultdict(dict)
            for key,value in F:
                i1,i2,r,l,q=exps(key)
                buckets[l,r][i1,i2,q]=Q(value)
            for (l,r),vals in buckets.items():
                i0=min(e[0]for e in vals);j0=min(e[1]for e in vals)
                F0=C.from_dict({(e[0]-i0,e[1]-j0,e[2]):z for e,z in vals.items()})
                F1=F0.compose(P*f,P*(1-f),B)*W
                left=2-X+i0;right=2-Y+j0
                e=(1+left+right-p,-m,left,right,-j,-h)
                key=(c,k,(len(I),l,r,u,v,w))
                Z[key]=join(Z[key],(e,coef.v,F1))
    return Z
def project(rows,n,path=None):
    tic=time.perf_counter()
    Z=group(rows,n,path)
    print('group',len(Z),sum(len(v[-1])for v in Z.values()if v),round(time.perf_counter()-tic,2),flush=True)
    D=defaultdict(lambda:None)
    for (c,k,key),T in Z.items():
        if not T:continue
        e,v,G=T
        for i,(a,u,F)in alphavec(key).items():
            D[c,k,i]=join(D[c,k,i],(plus(e,a),u*v,G*F))
    print('project',len(D),round(time.perf_counter()-tic,2),flush=True)
    return {k:reduce(z)for k,z in D.items()if z}
def pack(Z):
    for key,(a,d,F)in sorted(Z.items()):
        yield [key,a,list(map(str,d.coeffs())),[(packed(p),str(v))for p,v in F.terms()]]
def load(path):
    with gzip.open(path,'rt',encoding='utf8')as fp:
        for line in fp:
            k,a,d,F=json.loads(line)
            yield tuple(k),(tuple(a),Poly(list(map(Q,d))),C.from_dict({exps(p):Q(v)for p,v in F}))
def batches(n,size=24,refresh=False):
    data=list(selected());out=defaultdict(lambda:None)
    for j in range(0,len(data),size):
        group0=data[j:j+size]
        p=folder(n)/f'alpha{size}_{j}.gz'
        if refresh or not p.is_file():
            T=project(group0,n)
            tmp=p.with_suffix('.part')
            save_lines(tmp,pack(T));tmp.replace(p)
        for k,F in load(p):out[k]=join(out[k],F)
        print('batch',j,len(group0),p.stat().st_size,flush=True)
    Z={k:reduce(v)for k,v in out.items()if v}
    save_lines(folder(n)/'alpha.gz',pack(Z))
    for k,(e,v,F)in sorted(Z.items()):print(k,e,v.degree(),len(F))
if __name__=='__main__':
    import sys
    batches(int(sys.argv[1])if len(sys.argv)>1 else 0,refresh='--refresh' in sys.argv)
