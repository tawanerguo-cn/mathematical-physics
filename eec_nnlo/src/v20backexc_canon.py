"""Unimodular reduction and slope audit for the 37 RR quotient integrals."""
from v20backexc_beta import *
from flint import fmpq_mpoly

@lru_cache(None)
def substitutions(names):
    R=Ctx.get(('u0','u1'))
    target={((0,0),):None, ((0,0),(1,0)):2, ((0,0),(0,1)):3, ((0,0),(0,1),(1,0)):4}
    basis=[]
    for name in names:
        p=fmpq_mpoly(name,ctx=R)
        assert all(c==1 for m,c in p.terms())
        basis.append([tokey(m) for m,c in p.terms()])
    changes=sorted((m for m in itertools.product((1,0,-1),repeat=4)if abs(m[0]*m[3]-m[1]*m[2])==1),key=lambda m:sum(abs(v-w)for v,w in zip(m,(1,0,0,1))))
    out=[]
    for a,b,c,d in changes:
        shifts=[]
        for poly in basis:
            points=[(a*x+c*y,b*x+d*y)for x,y in poly]
            i=min(x for x,y in points);j=min(y for x,y in points)
            red=tuple(sorted((x-i,y-j)for x,y in points))
            if red not in target:break
            shifts.append((i,j,target[red]))
        else:
            out.append(((a,b,c,d),shifts))
    assert out,names
    return out

def canonical(D):
    names=tuple(sorted(D))
    for m,shifts in substitutions(names):
        F=[(0,)*6]*5
        for name,(x,y,k) in zip(names,shifts):
            v=D[name]
            F[0]=axpy(F[0],v,x)
            F[1]=axpy(F[1],v,y)
            if k is not None:F[k]=plus(F[k],v)
        yield m,tuple(F)

@lru_cache(None)
def geometry():
    ids={i for i,r,n in signatures()}
    V={i:np.asarray(v,dtype=np.int64)for i,(e,M,v)in enumerate(geometries("mellin","RR"))if i in ids}
    S={i:np.asarray(s,dtype=np.int64)for i,(l,s)in enumerate(degrees("RR"))if i in ids}
    return V,S

def slopes(x,seed=101):
    V,S=geometry()
    i=x['i'];r=x['r']
    h=projection(V[i][r],S[i][r],2,d=5,seed=seed)
    return tuple(int(j<3)+h[j]for j in x['cols'])+(Q(1),Q(-2))

def dot(v,E):
    return sum(x*y for x,y in zip(v,E)if x)

def powers(L,C,E):
    return tuple((dot(p,E),dot(c,E))for p,c in L),tuple(dot(f,E)for f in C)

def poles(s,t):
    a,b,p,q,r=t
    return sum(s,())+(a,b,a+p+r,b+q+r,sum(t))

def options(x,A):
    seen=set()
    for vw,L,D in forms(x):
        for M,C in canonical(D):
            if (L,C)in seen:continue
            seen.add((L,C))
            s,t=powers(L,C,A)
            z=poles(s,t)
            yield sum(not w for w in z),vw,M,L,C,s,t

def audit():
    for n,x in enumerate(entries()):
        A=slopes(x,101)
        choices=list(options(x,A))
        v=min(choices,key=lambda t:t[0])
        print(n, len(choices),Counter(a[0]for a in choices), v[5],v[6],flush=True)
if __name__=='__main__':audit()
