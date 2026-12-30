"""Schwinger rescaling for the (13,15) and (13,15,15) complete FFf families."""
from v20jetF_ang import (b,h,clean,blank,ctx,Counter,defaultdict,Q,S,
                         lru_cache,product,oriented,wick,beta_powers,tensor)
from v20jet4 import series,results
from math import comb
from itertools import permutations
import json,time

def groups():
    T=defaultdict(dict)
    for I,J,P in series():
        if I not in ([13,15],[13,15,15]):continue
        for c,k,X,D,p,q in P:
            if c==3:T[len(I),tuple(J)][k,tuple(X),tuple(D)]=Q(p,q)
    assert sum(map(len,T.values()))==1324
    for i,j in ((5,7),(12,14)):
        A=T.pop((2,(i,j)))
        B=T[2,(j,)]
        assert len(A)==len(B)==50
        assert all(A[k,(x[0],x[1]+1,*x[2:]),d]==u for (k,x,d),u in B.items())
    for (n,J),r in T.items():
        for (k,X,D),c in r.items():
            yield (n,J),int(J in ((5,),(7,),(12,),(14,))),k,X,D,c

def diagram(L,e):
    if len(L)<=2:
        yield from tensor(L,e)
        return
    assert len(L)==3
    F=(0,0)
    terms=defaultdict(blank)
    for sig in permutations(range(3)):
        cycles=3 if sig==(0,1,2) else 2 if any(i==j for i,j in enumerate(sig)) else 1
        for bits in product(range(2),repeat=3):
            l=sum(bits)
            coef=h**cycles
            for j in range(l):coef*= (e-j)/(h+j)
            prod=[]
            for i,j in enumerate(sig):
                if bits[i]:prod.extend([(F,L[i]),(F,L[j])])
                else:prod.append((L[i],L[j]))
            terms[l,tuple(sorted(tuple(sorted(t))for t in prod))]+=coef
    for (l,t),k in terms.items():yield l,k,t

def covariance(i,j):
    if 2 in (i[0],j[0]):
        l=i[1]+j[1]
        yield (0,1,0,-l,l,0),(-1)**l
    elif 2 in (i[1],j[1]):
        l=i[0]+j[0]
        yield (1,0,-l,0,0,l),(-1)**l
    else:
        yield from wick(i,j)

@lru_cache(None)
def angular(n,D):
    p,u,v,r,w=D
    pureA,pure=max(0,p),max(0,r)
    assert not (pureA and pure)
    p,r=max(0,-p),max(0,-r)
    assert min(p,r,u,v,w)>=0,(n,D)
    d=n-3-sum(D)
    assert d in range(-1,4)
    e=d-3*b
    lines=[(0,1)]*u+[(1,0)]*v+[(1,1)]*w+[(2,0)]*pure+[(0,2)]*pureA
    out=defaultdict(blank)
    rise=S([1])
    for j in range(d):rise*=1-2*b+j
    for k,f,T in diagram(lines,e):
        parts=defaultdict(int)
        for V in product(*(tuple(covariance(*W)) for W in T)):
            key=tuple(sum(m[l]for m,_ in V)for l in range(6))
            s=1
            for m,t in V:s*=t
            parts[key]+=s
        for (i,j,a,c,q,y),s in parts.items():
            for (g,A,B,U,V,Z),coef in beta_powers(p,r,i,j,d-k).items():
                out[g,A+a+p-2*pureA,B+c+r-2*pure,U,V,Z,q,y]+=coef*f*s*rise
    return {key:val/(b*b*(-2*b if d==-1 else 1))for key,val in clean(out).items()}

@lru_cache(None)
def wfactor(m):
    """b times the shifted w integral as 1,T times z^u (1-z)^v; z=x1."""
    assert m in range(-2,4)
    out=defaultdict(blank)
    if m==-2:
        out[0,0,0]-=b/(2*b-1)
        c=(5+8*b)/(2*b-1)
        for j in range(5,-1,-1):
            out[0,1,j-6]-=c*b/(8*b+j) if j else c/8
            c*=((6*b+j)/(8*b+j) if j else Q(3,4))
        out[1,1,-6]+=c
        return clean(out)
    for i in range(m+2):
        coef=comb(m+1,i)*(-1)**(m+1-i)
        c=S([coef])
        for j in range(4-i,-1,-1):
            y=c/(8*b+j) if j else None
            out[0,-m-1,m+1-i-(5-i-j)]-=y*b if j else c/8
            c=c*((6*b+j)/(8*b+j) if j else Q(3,4))
        out[1,-m-1,m+1-i-(5-i)]+=c
    return clean(out)

def build():
    T=defaultdict(blank)
    for key,J,l,X,D,z in groups():
        if min(D[:4])>=0:continue
        n=key[0]
        X,D=oriented((),X,D)
        p,r=-D[0],-D[3]
        i,j,k,m=X
        q0=7-n+i+j+k-J
        y0=7-n+i+j+m
        u0=-3-i-k-2*p
        v0=-3-j-m-2*r
        for (g,A,B,U,V,Z,q,y),w in angular(n,D).items():
            for (c,o,t),v in wfactor(3-n+j).items():
                K=q0+q+o,y0+y+o,0,B+m,V,v0-o-t,t,A+k,U,u0,Z
                T[key,4*c+g,K]+=z*b**l*w*v
    return clean(T)

if __name__=='__main__':
    start=time.monotonic()
    T=build()
    print(len(T),min(v.prec for v in T.values()),Counter((key,g//4)for key,g,K in T))
    print([(min(a),max(a))for a in zip(*(K for key,g,K in T))])
    for v in (0,1):
        print(v,Counter((g%4,t.valuation() if hasattr(t,'valuation') else next((i for i in range(t.prec)if t[i]),20))for (k,g,x),t in T.items()if g//4==v))
    print('time',time.monotonic()-start)
