"""Normalize an individual leaf transfer by the parent mass after its removal."""
from v20jfull_triangle import *
def transform(D,E,subs,extra,jac,axes):
    H={}
    M={}
    for k,A in D.items():
        P=pp(k)
        factors={}
        for i,(a,b)in subs.items():
            f=fkey(b);factors[f]=factors.get(f,[])+[i]
        power0={f:max(sum(u[i] for i in inds)for u,c in k)for f,inds in factors.items()}
        T=ring().constant(0)
        g=ring().gens()
        for u,c in k:
            B=ring().constant(c)
            for i,d in enumerate(u):
                if d:B*=(subs[i][0]if i in subs else g[i])**d
            for f,n in power0.items():
                m=n-sum(u[i]for i in factors[f])
                if m:B*=pp(f)**m
            T+=B
        vals=[(T,1),*[(pp(f),-n)for f,n in power0.items()if n]]
        for f,s in vals:expand(H,f,identity(1),int(A[0,0])*s)
        M[k]=vals
    for f,n in [*jac,*extra,*[(g[i],1)for i in axes]]:expand(H,f,sparse(1))
    K=Set(H);J=K.product(jac)
    B=[K.product(M[k])for k in Set(D).keys]
    R=defaultdict(Poly)
    for h,q in E.items():
        t=J
        for val,n in zip(B,h):
            if n:t=mul(t,power(val,n))
        R[t[1]]+=t[0]*q
    return clean({k:exact(v)for k,v in H.items()},{h:q for h,q in R.items()if q})
def ratio(D,E,root,leaf,gauge,p,inv=False):
    x=ring().gens();one=ring().constant(1)
    a=x[root];b=x[7+leaf];m=1+b
    sub={root:(a*b if inv else a,m),7+leaf:(a if inv else a*b,m),gauge:(one,one)}
    return transform(D,E,sub,[],[(a,1),(m,-2)],set(choosevars(p))-{gauge})
def splitold(k,c,data=None):
    I,p,J=k
    if data is None:data=cases(c)[k]
    assert p==(1,2,3) and J==(5,)
    D,E=hybrid(k,data,((2,(9,)),));K=Set(D)
    x,y,r,s,u,v,t,a,d,z,e,w=ring().gens()
    i=K.lookup.get(fkey(r+z));j=K.lookup[fkey(x+r+z)]
    if i is None:return [(D,E)]
    R=pfrac(D,E,i,j)
    return [clean(D,{u:q for u,q in R.items()if (u[i]<0)==m}) for m in (False,True)if any((u[i]<0)==m for u in R)]
def cuts(k,c,data=None):
    pieces=splitold(k,c,data)
    out=[]
    for D,E in pieces:
        V=poss(D,k[1])
        if V:
            out.append((D,E,V[0][-2]))
        else:
            D,E=ratio(D,E,1,2,3,k[1])
            L=[v for v in paths0([pp(f)for f in D],m=(0,1,2,8,9,10))if not v[0]and (not v[1]or v[3][-1]==2)]
            out.append((D,E,L[0][-2]))
    return out
def run(k,c,show=False):
    wr=[]
    for D,E,order in cuts(k,c):
        if show:print('part',len(E),order,flush=True)
        q=push(D,E,order,show,compact=True)
        wr.append(q)
    return total(wr)
if __name__=='__main__':
    ctx.cap=15
    k=((15,),(1,2,3),(5,))
    for c in (0,1):
        t=run(k,c,True)
        print('done',c,t,flush=True)
        (results/('v20jfull_ratio'+str(c)+'.json')).write_text(json.dumps(t,indent=1),encoding='utf8')
