"""RR m=2. Project the three-particle face before any angular decomposition."""
from functools import lru_cache
from collections import defaultdict,Counter
from itertools import product,combinations
from math import comb,factorial,prod
from flint import fmpq_poly as Poly,fmpq as Q,fmpz_mpoly_ctx
from v20input import results,getlines
from v20a3 import directions,degrees
import time

# Order 01,02,12,03,13,23,04,14,24,34 after relabelling the cluster 012.
order=((0,1),(0,2),(1,2),(0,3),(1,3),(2,3),(0,4),(1,4),(2,4),(3,4))
ed0=list(combinations(range(5),2))
def rays():
    for i,((e,_,V),(L,S)) in enumerate(zip(directions('RR'),degrees('RR'))):
        for v,l,s in zip(V,L,S):
            if v[2]!=1 or s!=2:continue
            c={(1,0):2,(0,1):3,(-1,-1):4}[tuple(v[:2])]
            mask=3|1<<c
            assert v[3:]==[int(c==4)-int((m&mask)==m)for m in sorted(set(e))]
            yield i,c,l
@lru_cache(None)
def data():
    return list(getlines('RR'))
def relabel(m,legs):
    return sum(1<<j for j,i in enumerate(legs) if m>>i&1)
def physical(i,c):
    e,T=data()[i]
    legs=(0,1,c)+tuple(k for k in (2,3,4)if k!=c)
    E=tuple(relabel(t,legs)for t in e)
    # All three angular propagators can be disentangled without an extra regulator.
    L=[(E,1,False)]
    if 5 in E and 6 in E and 7 in E:
        L=[];v=list(E)
        assert E.count(5)==E.count(6)==1
        while 7 in v:
            for a in (5,6):
                z=v.copy();z[z.index(a)]=3
                L.append((z,-1,False))
            v[v.index(7)]=3
        L.append((v,1,False))
    for E,sign,_ in L:
        p=legs
        if 6 in E and 7 in E:
            p=(1,0)+legs[2:]
            E=[relabel(t,(1,0,2,3,4))for t in E]
        assert (6 not in E)or(7 not in E and 5 in E)
        t=tuple(ed0.index(tuple(sorted([p[j],p[k]]))) for j,k in order)
        yield tuple(sorted(E)),sign,t,T

# Polynomials in r_c = X, y=x/X, t=r3, r4=1-t, with (t*(1-t)) extracted.
# Named edge variables p,q,r = X w01, X w02, X w12.
# a_i = t w_i3, d_i = (1-t) w_i4, z=w34.
F=fmpz_mpoly_ctx.get(tuple('XtpqraABdDEz'))
X,t,p,q,r,a,A,B,d,D,E,z=F.gens()
def det(M):
    if len(M)==1:return M[0][0]
    return sum((-1)**j*e*det([row[:j]+row[j+1:]for row in M[1:]]) for j,e in enumerate(M[0]))
@lru_cache(None)
def polynomials():
    u=1-t
    M=[[1+B+E,-B,-E,q],
       [-X*B,t+X*B+t*u*z,-t*u*z,X*a],
       [-X*E,-t*u*z,u+X*E+t*u*z,X*d],
       [-r,-A,-D,p]]
    d0=det([row[:3]for row in M[:3]])
    T=d0*(1+a+d+q)*(1+A+D+r)
    U=(1+X)*det(M)
    def cut(M,n):
        return F.from_dict({(0,)+m[1:]:v for m,v in M.terms()if int(m[0])==n})
    assert cut(d0,0)==t*u*(1+B+E)*(1+z)
    assert cut(U,0)==t*u*(1+z)*((1+B+E)*p+q*r)
    return [(k,0,0,cut(d0,k))for k in range(1,3)if cut(d0,k)]+[
        (k,j,1,cut(p0,k))for j,p0 in enumerate((T,U))for k in range(1,5)if cut(p0,k)]
@lru_cache(None)
def fall(a,b,m):
    return prod((Poly([a-k,b])for k in range(m)),start=Poly([1]))
@lru_cache(None)
def expansion(n):
    # (i,l,y-power,total edge powers extra, t power) -> polynomial b coefficient.
    acc=defaultdict(Poly)
    def put(k,w,j,i,l,p0,q0):
        if k==n:
            for m,v in p0.terms():
                assert not m[0]
                acc[i,l,j,int(m[1]),tuple(map(int,m[2:]))]+=q0*Q(v)
            return
        for idx in range(w,len(opts)):
            deg,dy,dk,f=opts[idx]
            for h in range(1,(n-k)//deg+1):
                nn=l if dk else i
                coeff=fall(-3-nn,-2,h) if dk else fall(2-nn,1,h)
                if f is None:
                    coeff=fall(-3 if dy else -1,-4 if dy else -3,h)
                    put(k+h,idx+1,j+dy*h,i,l,p0,q0*coeff/factorial(h))
                else:
                    put(k+h*deg,idx+1,j+dy*h,i+(1-dk)*h,l+dk*h,p0*f**h,q0*coeff/factorial(h))
    opts=polynomials()+[(1,0,0,None),(1,1,0,None)]
    put(0,0,0,0,0,F.constant(1),Poly([1]))
    return dict(acc)
@lru_cache(None)
def split(num,src):
    # Signed derivatives acting only on the numerator.
    out=[]
    for ks in product(*(range(1+min(m,n))for m,n in zip(num,src))):
        top=tuple(n-k for n,k in zip(num,ks))
        tail=tuple(m-k for m,k in zip(src,ks))
        c=prod((-1)**k*comb(m,k)*comb(n,k)*factorial(k)
               for k,n,m in zip(ks,num,src))
        out.append((top,tail,c))
    return out
@lru_cache(None)
def powers(E,top,sh):
    # Expand the remaining powers of links in Schwinger variables.
    # w_3i t = sum_M V_M * (t if M includes spectator 4 else 1).
    W=sorted(set(E))
    init=(0,0,tuple(E.count(m)for m in W))
    L={init:1}
    for k0,((i,j),d) in enumerate(zip(order+order[:3],top+sh)):
        if not d:continue
        indices=[k for k,v in enumerate(W)if v>>i&1 and v>>j&1 and ((k0<3)==(v<8))]
        for _ in range(d):
            T=Counter()
            for (s,t0,e),a0 in L.items():
                for k in indices:
                    u=list(e);u[k]+=1
                    flag=i<3
                    T[s+int(flag and j==3),t0+int(flag and j==4),tuple(u)]+=a0
            L=T
    den=prod(factorial(E.count(i)-1)for i in W)
    out=[]
    for (s,t0,e),u in L.items():
        val=dict(zip(W,e))
        t1=s-sum(d for m,d in val.items()if m&24==8)
        t2=t0-sum(d for m,d in val.items()if m&24==16)
        D3,D5,D6,D7=[val.get(j,0)for j in (3,5,6,7)]
        hard=Counter()
        for m,d0 in val.items():
            if m>=8:hard[(m&7)+(8 if m&24==24 else 0)]+=d0
        c=Q(u*prod(factorial(d0-1)for m,d0 in val.items()if m>=8 or m==3 or (m==5 and D7)),den)
        out.append((t1,t2,(D3,D5,D6,D7),tuple(sorted(hard.items())),c))
    return out
@lru_cache(None)
def inner(m):
    i,j,k=m
    out=[]
    for q0 in range(j+1):
        for r0 in range(k+1):
            for w in range(min(q0,r0)+1):
                coeff=comb(j,q0)*comb(k,r0)*comb(q0,w)*comb(r0,w)*factorial(w)*(-1)**w
                out.append((i+q0+r0-w,j-q0,k-r0,(0,r0-w,q0-w),coeff))
    return out
def plus(L,k,x):
    if x:L[k]=L[k]+x if k in L else x
def source_rows(i,c,n,col=None):
    for E,sign,tmap,T in physical(i,c):
        d=sum(m<8 for m in E)
        U=defaultdict(list)
        for color,j,m,p0,q0 in T:
            if col is not None and color!=col:continue
            w=n-4+d-sum(int(m[tmap[i]])for i in range(3))
            if w<0:continue
            U[w,color,tuple(int(m[t])for t in tmap)].append((j,Q(p0*sign,q0)))
        for (w,color,m),L in U.items():
            b0=[Q(0)]*(max(j for j,v in L)+1)
            for j,v in L:b0[j]+=v
            yield E,w,color,m,Poly(b0)
@lru_cache(None)
def reduction(n,E,m,i,l,j,t0,num,sh,schur=False):
    # s=r3 and 1-s=r4.  alpha=A+2b, lambda=L+b.
    A=3+l;L=n-3-j;a0=A+L;H=A-2+i-schur*l
    T=defaultdict(Q)
    for top,F0,c0 in split(num,m):
        for k,j5,j6,P0,c1 in inner(F0[:3]):
            v=L-k
            z=tuple(m+h for m,h in zip(top[:3],P0))+top[3:]
            for s0,s1,(D3,D5,D6,D7),hard,c2 in powers(E,z,sh):
                r0=1+sum(m[3:6])+t0-i-l*(not schur)+s0
                r1=1+sum(m[6:9])-i-l*(not schur)+s1
                # YC logarithmic weights of the five Laplace parameters.
                g0=a0+j5+F0[3]+F0[6];g1=a0+j6+F0[4]+F0[7]
                a2=a0-2+i-F0[0]+D3
                g2=a2+F0[5]+F0[8];gH=H+F0[9]
                w=v+D3
                if D7:
                    assert not D6
                    # C=(A7)*(B2+A5+A7)
                    d=-w;R=D7+w;P5=D5
                    GK=(R,)
                else:
                    assert D5 and D6
                    d=R=P5=0
                    GK=(-w,D5+w,D6+w)
                    g0-=D5+w;g1-=D6+w
                radial=g0+g1+g2+gH+d-R-P5-sum(y for _,y in hard)
                # Y0=a,Y1=1,Y2=V-t,Y2'=t,YH=h. Measure da dV dt dh.
                ex=[0]*16
                ex[1]=g0-1
                ex[8]=gH-1
                ex[15]=-radial
                for h0,q0 in hard:ex[h0]-=q0
                ex[2]=0
                if D7:
                    ex[4]+=g2-a2  # derivatives hit BOTH B2 and B2+A7+A5
                    ex.extend((a2-1,d-1,-R,-P5))
                else:ex[4]+=g2-1
                T[(r0,r1,A,a0,a2,H,radial,GK),tuple(ex)]+=c0*c1*c2
    return {k:v for k,v in T.items()if v}
@lru_cache(None)
def rational(k):
    # Drop common regular Gamma(1+s*b) factors for each of the two shapes.
    from v20rvjet_rat import poch
    r0,r1,A,a0,a2,H,radial,GK=k
    v=poch(r0,1)*poch(r1,1)*poch(radial,7)
    v/=poch(r0+r1,2)*poch(A,2)*poch(a0,3)*poch(a2,2)*poch(H,1)
    for m,g0 in enumerate(GK):v*=poch(g0,1 if m or len(GK)==1 else -1)
    return v
@lru_cache(None)
def shifted(w,E,m,patch):
    active=tuple(any(u>=8 and u>>i&1 and u>>j&1 for u in E)for i,j in order[:3])
    out=[]
    for sh in product(*(range(w+1 if d else 1)for d in active)):
        if sum(sh)>w or (patch and not any(sh)):continue
        t=tuple(x+y for x,y in zip(m[:3],sh))+m[3:]
        r=Q((-1)**sum(sh),prod(factorial(q)for q in sh))
        out.append((t,sh,w-sum(sh),r))
    return out

def rows(n,sel=None,col=None,progress=False,patch=False):
    from v20rvjet_rat import R
    t0=time.time()
    flag=defaultdict(dict);L={}
    count=0
    for id0,(i,c,lo) in enumerate(rays()):
        if sel is not None and (i,c)not in sel:continue
        if n<lo:continue
        for E,w,C,m,z0 in source_rows(i,c,n,col):
            for mt,sh,w0,u0 in shifted(w,E,m,patch):
              for (d,l,j,t1,top),q0 in expansion(w0).items():
                for (g,ex),q1 in reduction(n,E,mt,d,l,j,t1,top,sh).items():
                    plus(L,(C,g,ex),z0*q0*(q1*u0))
                    count+=1
        if progress and id0%40==0:print('rays',id0,i,count,len(L),round(time.time()-t0,1),flush=True)
        reduction.cache_clear()
    for (C,g,ex),u in L.items():
        if u:plus(flag[C,len(ex)==20],ex,rational(g)*R(u))
    return {k:{m:x for m,x in d.items()if x}for k,d in flag.items()}
def save(n):
    import gzip,json
    T=rows(n,progress=True)
    out=[]
    for (c,b),W in sorted(T.items()):
        print(c,b,len(W),min((x.val()for x in W.values()),default=None),flush=True)
        out.extend([c,b,m,list(map(str,x.u.coeffs())),list(map(str,x.v.coeffs()))]for m,x in W.items())
    p=results/f'v20rpair_{n}_raw.json.gz'
    p.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
def load(n,method='raw'):
    import gzip,json
    from v20rvjet_rat import R
    T=defaultdict(dict)
    for c,b,m,u,v in json.loads(gzip.decompress((results/f'v20rpair_{n}_{method}.json.gz').read_bytes())):
        T[c,b][tuple(m)]=R(Poly([Q(t)for t in u]),Poly([Q(t)for t in v]))
    return T
if __name__=='__main__':
    import sys
    for n in sys.argv[1:]:save(int(n))
