"""Two consecutive twisted Hermite reductions at x=Pf and P.
The coefficient ring for the first reduction is Q(b)[P,1/P,1/(1-P),1/(2-P)]."""
from functools import lru_cache
from collections import defaultdict
import json,time,gzip
from v20r01_project import C,P,f,B,one,zero,minimum,plus,sub,lcm,poly,U,load,folder,pack,save_lines
from v20r01_de import F,PDE,inv,sparse
from v20rvjet_rat import R,b,Q,P as Poly

@lru_cache(None)
def func(t):
    x,y,z=t
    assert min(t)>=0
    return P**x*(1-P)**y*(2-P)**z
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
def reduce1(T):
    if not T:return None
    a,d,F=T
    a=list(a)
    for i,v in enumerate((P,1-P,2-P)):
        while True:
            q,r=divmod(F,v)
            if r:break
            F=q;a[i]+=1
    return tuple(a),d,F

Z=(0,0,0)
def scale(T,u=1,a=Z):
    if not T or not u:return None
    e,v,F=T
    if isinstance(u,R):return plus(a,e),v*u.v,F*poly(u.u)
    return plus(a,e),v,F*u

def poles(level):
    return (0,P,one,P-1)if not level else (0,1,2)
@lru_cache(None)
def diff(level,i,j):
    z=poles(level)[i]-poles(level)[j]
    if level:return Z,Q(1,z)
    for e,T in ((Z,one),((1,0,0),P),((0,1,0),1-P),((0,0,1),2-P)):
        if z==T:return e,1
        if z==-T:return e,-1
    raise ValueError(z)
@lru_cache(None)
def pw(level,i,k):
    if not k:return Z,1
    if not i:return Z,0
    if level:return Z,i**k
    if i==1:return (k,0,0),1
    if i==2:return Z,1
    return (0,k,0),(-1)**k
def shift(T,l,i,k):
    e,u=pw(l,i,k)
    return scale(T,u,e)

def partial(level,n,powers,T,out,key):
    """x^n/product(x-a_i)^p_i, with coeff T. out[(pole,degree)][key].
    A pole index -1 denotes a polynomial monomial."""
    if not T:return
    I=[j for j,k in enumerate(powers)if k]
    if not I:
        q=out[-1,n]
        q[key]=join(q.get(key),T)
        return
    i=I[0]
    if len(I)>1:
        j=I[1]
        e,u=diff(level,i,j)
        for k,s in ((j,1),(i,-1)):
            t=powers.copy();t[k]-=1
            partial(level,n,t,scale(T,s*u,sub(Z,e)),out,key)
        return
    h=powers[i]
    # Expand by exact successive divisions by (x-a_i).
    if n and h:
        v=powers.copy();v[i]-=1
        partial(level,n-1,v,T,out,key)
        if i:partial(level,n-1,powers,shift(T,level,i,1),out,key)
    else:
        q=out[i,h];q[key]=join(q.get(key),T)

def times(V,A,u=1):
    W={}
    for i,T in V.items():
        if T:
            for j,x in A[i]:
                W[j]=join(W.get(j),scale(T,x*u))
    return {i:z for i,z in W.items()if z}
def add(out,V,s=1,e=Z):
    for j,x in V.items():
        out[j]=join(out.get(j),scale(x,s,e))

def hermite(D,level):
    M=tuple(map(sparse,(F,PDE)[level]))
    # d(x^(k+1)Y) has vanishing continued endpoint integrals.
    top=max((k for j,k in D if j<0),default=-1)
    for k in range(top,-1,-1):
        U0=D.pop((-1,k),None)
        if not U0:continue
        T=times(U0,inv(level,k+1),-b)
        for i,A in enumerate(M):
            if not i:continue
            W=times(T,A)
            if not W:continue
            for j in range(1,k+1):
                e,u=pw(level,i,j)
                add(D[-1,k-j],W,u,e)
            e,u=pw(level,i,k+1)
            add(D[i,1],W,u,e)
    # d((x-a_i)^(-k+1)Y), for k>=2.
    top=max((k for j,k in D),default=1)
    for k in range(top,1,-1):
        for i in range(len(M)):
            V0=D.pop((i,k),None)
            if not V0:continue
            T=times(V0,inv((level+1)*10+i,1-k),-b)
            for j,A in enumerate(M):
                if i==j:continue
                W=times(T,A)
                if not W:continue
                e,u=diff(level,i,j)
                # 1/(s^(k-1)(s+a_i-a_j)) as single poles in s or s+a_i-a_j.
                for m in range(1,k):
                    add(D[i,k-m],W,(-1)**(m-1)*u**m,tuple(-x*m for x in e))
                add(D[j,1],W,(-u)**(k-1),tuple(-x*(k-1)for x in e))
    return {(i,k):reduce1(v)for (i,j),W in D.items()for k,v in W.items()if v and j==1}

def xstage(rows):
    out=defaultdict(dict)
    for i,((p,m,f0,g0,x,y),v,Q0)in rows.items():
        # f=x/P, 1-f=(P-x)/P, 1-Pf=1-x, 1-P(1-f)=x-(P-1).
        P0=p-f0-g0-1
        Q0=Q0*f**max(0,f0)*(1-f)**max(0,g0)*(1-P*f)**max(0,x)*(1-P+P*f)**max(0,y)
        # Positive exponents were included in Q0 as functions of f, not x.
        P0+=max(0,f0)+max(0,g0)
        co=(-1)**((min(g0,0)+min(x,0))%2)
        Qn=defaultdict(dict)
        for (e,h,j),z in Q0.terms():
            Qn[int(h)][int(e),0,int(j)]=z
        poles0=[max(0,-e)for e in(f0,g0,x,y)]
        for h,T in Qn.items():
            T0=((P0-h,m,0),v,C.from_dict(T)*int(co))
            partial(0,h,poles0,T0,out,i)
    return hermite(out,0)

def Pstage(rows):
    out=defaultdict(dict)
    for (i,r),((p,m,h),v,Q0)in rows.items():
        e=(p,m,h)
        Q0=Q0*func(tuple(max(0,k)for k in e))
        coeff=(-1)**((min(m,0)+min(h,0))%2)
        Qn=defaultdict(dict)
        for (j,f0,k),z in Q0.terms():
            assert not f0
            Qn[int(j)][0,0,int(k)]=z
        poles0=[max(0,-u)for u in e]
        for j,T in Qn.items():
            T0=(Z,v,C.from_dict(T)*int(coeff))
            partial(1,j,poles0,T0,out,5*i+r)
    D=hermite(out,1)
    V={}
    for k,(e,v,Q0)in D.items():
        assert e==Z and not any(Q0.degrees()[:2])
        p=Poly([0])
        for (j,h,t),z in Q0.terms():p[int(t)]=z
        V[k]=R(p,v)
    return V
def save(n,small=None):
    path=folder(n)
    D=defaultdict(dict)
    for (c,k,i),v in load(path/'alpha.gz'):D[c,k][i]=v
    keys=list(D)if small is None else small
    tic=time.perf_counter()
    out={}
    for c,k in keys:
        T=xstage(D[c,k])
        print('x',c,k,len(T),[min(q)for q in zip(*(u[0]for u in T.values()))],round(time.perf_counter()-tic,2),flush=True)
        U0=Pstage(T)
        print('P',c,k,len(U0),min((q.val() for q in U0.values()),default=None),round(time.perf_counter()-tic,2),flush=True)
        if small is None:
            save_lines(path/f'x{c}_{k}.gz',pack(T))
            for (j,i),z in U0.items():out[c,k,j,i]=z
    if small is None:
        save_lines(path/'coeff.gz',([k,list(map(str,z.u.coeffs())),list(map(str,z.v.coeffs()))]for k,z in out.items()))

def coeff(n):
    with gzip.open(folder(n)/'coeff.gz','rt',encoding='utf8')as fp:
        for line in fp:
            k,t,v=json.loads(line)
            yield tuple(k),R(Poly(list(map(Q,t))),Poly(list(map(Q,v))))
if __name__=='__main__':
    import sys
    save(int(sys.argv[1])if len(sys.argv)>1 else 0)
