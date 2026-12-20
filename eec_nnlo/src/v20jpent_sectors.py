"""Rational audit of the first two Mellin poles from the six-fold cut-1 Euler form."""
from v20jpent_poles import *
from flint import fmpz_mat
from collections import defaultdict
import numpy as np
def powers(j):return [4 if j else 1,4,-8,0,-3 if j else 0,2,0 if j else -3,1,0,-2 if j else 1,0,0,-2,0]
def cones(j):
    w0,x,y=aggregate(j)
    l=list(x.terms());r=list(y.terms())
    mons=[np.array([m for m,c in row],dtype=np.int32)for row in (l,r)]
    q=[[c for m,c in row]for row in (l,r)]
    sup=[np.array([m for m,q in t.terms()for j in range(int(q))],dtype=np.int32)for t in P]
    alpha=powers(j)
    for M in fans(j):
        mi=np.array(M,dtype=np.int32).T
        p0=np.array([weights(v)for v in M],dtype=np.int32).T
        off=np.array(w0,dtype=np.int32)@p0
        T=[{},{}]
        for t in (0,1):
            a=mons[t]@mi+off
            for ix in np.flatnonzero(np.sum(a>0,axis=1)<=1-t):
                T[t][tuple(map(int,a[ix]))]=q[t][ix]
        if not any(T):continue
        forms=[]
        for l0,(a,r0,p)in enumerate(zip(w0,alpha,sup)):
            if len(p)>1 and (a or r0):
                rows=[tuple(map(int,k))for k in p@mi-p0[l0]if any(k)]
                assert len(rows)==len(p)-1
                forms.append((a,r0,rows))
        yield M,forms,T
def circ(M,forms,T,j,which):
    # For which >= 0, take full poles on five faces and return a rational 1-d form.
    # For which < 0 return constant and linear coefficients at the full corner.
    whole=which<0
    ids=tuple(i for i in range(6)if i!=which)
    zs=(0,)*len(ids)
    def pack(v):return tuple(v[i]for i in ids)
    def free(v):return v[which]if not whole else 0
    zero=(Q(0),Q(0))
    cur={}
    for k in range(1+int(whole)):
        for m,q in T[k].items():
            p=pack(m)
            if max(p)>0:continue
            key=(p,free(m),0)
            a,b=cur.get(key,zero)
            cur[key]=(a+q,b)if not k else(a,b+q)
    if not cur:return {}
    n0=0
    for power,shift,R in forms:
        if not whole and not power:continue
        bound=[-min(p[0][k]for p in cur)for k in range(len(ids))]
        base=[];rest=[]
        for v in R:
            t=pack(v)
            if t==zs:base.append(free(v))
            elif all(a<=b for a,b in zip(t,bound)):rest.append((t,free(v)))
        mult=0
        if base:
            base.sort()
            assert len(base)==1 or base==[base[0],base[0],base[0]*2],base
            assert not n0 or base[0]==n0
            n0=base[0];mult=1 if len(base)==1 else 2
        if not base and not rest:continue
        new={}
        for (p,r,l),(a,b)in cur.items():
            key=(p,r,l+power*mult)
            new[key]=(a,b)
        cur=new.copy()
        i=0
        while rest and new:
            temp={}
            h=power-i
            if not whole and not h:break
            for (p,r,l),(a,b)in new.items():
                x=a*h/(i+1);z=(b*h+a*shift)/(i+1)if whole else Q(0)
                if not x and not z:continue
                for t,k in rest:
                    q=tuple(v+w for v,w in zip(p,t))
                    if max(q)>0:continue
                    key=(q,r+k,l-mult)
                    x0,z0=temp.get(key,zero)
                    temp[key]=(x0+x,z0+z)
            for key,(x,z)in temp.items():
                x0,z0=cur.get(key,zero)
                cur[key]=(x0+x,z0+z)
            i+=1;new=temp
    return {(r,l,n0 or 1):(x,z)for (p,r,l),(x,z)in cur.items()if p==zs and (x or z)}
def inv(B,sl):
    n=B.count(0)
    r=[Q(1)]+[Q(0)]*n
    for b,s in zip(B,sl):
        if not b:
            assert s
            r=[x/s for x in r]
        else:
            for k in range(n+1):r[k]=(r[k]-(s*r[k-1]if k else 0))/b
    return r
@lru_cache(None)
def pieces(j):
    out=[]
    for n,(M,R,T)in enumerate(cones(j)):
        den=[angle(j,v)for v in M]
        size=Q(abs(int(fmpz_mat(M).det())))
        for k in range(-1,6):
            A=circ(M,R,T,j,k)
            if A:out.append((M,den,size,k,A))
    return out
def get(j,f=(0,0,1,0,0,0)):
    out=defaultdict(Q)
    for M,den,size,k,A in pieces(j):
        shift=[dot(f,v)for v in M]
        if A:
            inv0=inv([x for i,x in enumerate(den)if i!=k],[x for i,x in enumerate(shift)if i!=k])
            for i,g in enumerate(inv0):
                l=i-len(inv0)+1
                for (r,p,d),(x,z)in A.items():
                    if k<0:
                        out[-6,l,1,0,1]+=x*g*size
                        out[-5,l,1,0,1]+=z*g*size
                    else:out[-5,l,r,p,d]+=x*g*size
    return {k:v for k,v in out.items()if v}
import sympy as sy
@lru_cache(None)
def integral(r,p,d):
    if p==0:return sy.S.One/r if r else sy.S.Zero
    if p>0:return integral(r,p-1,d)+integral(r+d,p-1,d)
    if p==-1:
        if r<=0:return integral(r,0,d)-integral(r+d,p,d)
        if r>d:return integral(r-d,0,d)-integral(r-d,p,d)
        t=sy.Rational(r,2*d)
        return sy.expand((sy.digamma(t+sy.S.Half)-sy.digamma(t))/(2*d))
    low=sy.binomial(p+1,-r//d)if r<=0 and not r%d else 0
    return ((r+d*(p+1))*integral(r,p+1,d)-sy.S(2)**(p+1)+low)/(d*(p+1))

def scan(j,F):
    for f in F:
        sums=defaultdict(lambda:sy.S.Zero)
        for (n,k,r,p,d),q in get(j,f).items():sums[n,k]+=sy.Rational(str(q))*integral(r,p,d)
        result={(n,k):sy.simplify(sums[n,k])for n in (-6,-5) for k in range(min([0]+[i for m,i in sums]),1)}
        print(j,f,result,flush=True)
        yield result

if __name__=="__main__":
    import json
    from pathlib import Path
    root=Path(__file__).resolve().parents[1]
    data={}
    for j in (0,2):
        out=get(j)
        F=[(0,0,1,0,0,0),(0,0,1,0,0,1)]
        answers=list(scan(j,F))
        assert all(not any(x.values()) for x in answers)
        data[j]=dict(charts=sum(1 for M in fans(j)),endpoint_moments=len(out),regulator_directions=F,
            results=[[[n,k,str(q)]for (n,k),q in A.items()]for A in answers])
        (root/f'build/v20jpent_sector{j}.json').write_text(json.dumps([[k,str(v)]for k,v in out.items()]),encoding='utf-8')
    (root/'results/v20jpent_sectors.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
