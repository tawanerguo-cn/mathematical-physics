"""Terminal t reduction and endpoint checks for the RR two-beam projection.
Identical t-IBP and zero-block projector to v20jettwin_107t,107project,
adapted to in-memory rows and to total weight five.
"""
from collections import defaultdict
from functools import lru_cache
from math import lcm
import json,sys
from flint import fmpq as Q, fmpq_series as Rat,ctx
from v20jettwin_107reduce import connection,union
from v20jettwin_107t import t,den,partial,clear,act
from v20jettwin_107project import inverse,decomp,normalize,boundary_vectors,act as vact
from v20jettwin_107words import products
from v20jettwin_107exact import top,periods,expgen,mult,split
from v20rftwin_double import stage,results,label,log,folder
import sympy as sy

def reduce_t(rows,cap=6):
    M=connection()[2];ctx.cap=max(ctx.cap,cap)
    total=union(*((p.degree(),m)for p,m in zip(den,M)))
    F=lambda:Rat([],prec=cap)
    b=Rat([0,1],prec=cap)
    D=defaultdict(lambda:defaultdict(F))
    for (_,_,i),p,z in rows:
        T=defaultdict(lambda:[Q(0)]*cap)
        for (j,k),v in z:T[j][k]+=Q(v)
        for n,d in T.items():
            v=Rat(d,prec=cap)
            for key,c in partial(tuple([0]*n+[1]),tuple(-k for k in p)).items():D[key][i]+=v*c
    def scatter(n,p,C,mult=1):
        if not C:return
        for key,w in partial(tuple(n.coeffs()),tuple(p)).items():
            V=D[key]
            for l,v in C.items():V[l]+=v*(w*mult)
    for k in range(max((n for i,d,n in D if d==0),default=-1),-1,-1):
        C=clear(D.pop((0,0,k),{}))
        W=defaultdict(F)
        for n in range(1,cap):
            C={i:-v*b/(k+1)for i,v in C.items()}
            for i,v in C.items():W[i]+=v
            C=act(C,total,F)
        for j,m in enumerate(M):
            p=[0]*len(M);p[j]=1
            q=t**(k+1)*den[j].derivative()-den[j].degree()*t**k*den[j]
            scatter(q,p,act(W,m,F))
    for k in range(max((d for i,d,n in D),default=1),1,-1):
        for i,h in enumerate(den):
            rows=[clear(D.pop((i,k,n),{}))for n in range(h.degree())]
            if not any(rows):continue
            assert h.degree()==1
            C=rows[0];W=defaultdict(F)
            for n in range(1,cap):
                C={j:v*b/(k-1)for j,v in C.items()}
                for j,v in C.items():W[j]+=v
                C=act(C,M[i],F)
            for j,m in enumerate(M):
                if i==j:continue
                p=[0]*len(M);p[i]=k-1;p[j]=1
                scatter(den[j].derivative(),p,act(W,m,F))
    out={k:clear(v)for k,v in D.items()if clear(v)}
    log('t_out',[(k,len(v),min(x.valuation()for x in v.values()))for k,v in out.items()])
    assert all(d==1 for i,d,n in out)
    return out

@lru_cache(None)
def spectrum():return decomp(connection()[2][0])
def project(data,ci):
    M=connection()[2]
    C=defaultdict(lambda:defaultdict(dict))
    for i,j,k,poly in data:
        for n,v in enumerate(poly):
            if Q(v):C[n][i,j][k]=Q(v)
    out=[]
    for n,weights in C.items():
        den=lcm(*(int(x.q)for v in weights.values()for x in v.values()))
        a={k:[int(v.get(j,0)*den)for j in range(882)]for k,v in weights.items()}
        d,u,w=inverse(a.get((0,0),[0]*882),M[0],spectrum())
        found={(0,0):u}
        for j,m in enumerate(M[1:],1):
            v=vact(w,m)
            for k,y in enumerate(((1,),(1,),(1,),(1,2),(0,2))[j]):
                z=a.get((j,k),[0]*882)
                found[j,k]=[d*x-y*t for x,t in zip(z,v)]
        for key,row in found.items():
            if any(row):
                assert key[0]<4
                out.append(((ci,n,*key),*normalize(d*den,row)))
    return out

@lru_cache(None)
def constants():
    G=periods(5)
    coeff={k:[split(v)for v in rows]for k,rows in top(G,5).items()}
    P=expgen(lambda j:-(-1)**j-(-2)**j,5)
    for a in (1,2):P=mult(P,[(-a)**j for j in range(6)])
    return G,coeff,[8*t for t in P]

def words(T):
    # The inherited reducer uses a total weight of 6. A shift by 1
    # avoids contracting the unused highest order of every color.
    # The row lcm can exceed signed 64 bits. Split the numerator
    # into exact signed 26-bit limbs before the checked CSR products.
    rows=[]
    for (ci,n,k,r),d,x in T:
        for j in range(0,max(map(abs,x),default=0).bit_length(),26):
            v=[((abs(a)>>j)&((1<<26)-1))*(1 if a>=0 else -1) for a in x]
            if any(v):rows.append((((ci,j),n+1,k,r),d,v))
    joined=defaultdict(Q)
    for (ci,j),n,key,w,v in products(rows):joined[ci,n-1,key,w]+=v*(1<<j)
    for key,v in joined.items():
        if v:yield (*key,v)

def evaluate(items):
    G,coef,_=constants()
    D=defaultdict(Q)
    count=0
    for ci,n,key,w,v in items:
        count+=1
        assert len(w)+n<=5
        if not v:continue
        for j,h in enumerate(coef[key][:6-n-len(w)]):
            for t,z in h:D[ci,n+j+len(w),w,t]+=v*z
    out=defaultdict(lambda:[[]for _ in range(6)])
    for (ci,n,w,t),v in D.items():
        if not v:continue
        if any(i>=3 for i in w):p=sy.Symbol('W'+''.join(map(str,w)))
        else:p=G(tuple((0,1,-1)[j]for j in w))
        out[ci][n].append(sy.Rational(str(v))*t*p)
    return {k:[sy.expand(sy.Add(*row))for row in V]for k,V in out.items()},count

def endpoints(T):
    # Compute all regularized initial values in the residual nilpotent block.
    M=connection()[2];V=boundary_vectors();L=[];rows=[]
    for (ci,n,l,k),d,x in T:
        if l:continue
        depth=0
        while any(x):
            for key,v in V.items():
                z=sum(int(a)*int(t)for a,t in zip(x,v))
                if z:L.append((depth,n,key,(),Q(z,d)))
            if n<5:
                for j,A in enumerate(M):
                    z=vact(x,A)
                    if not any(z):continue
                    assert j<4
                    for i,a in enumerate((1,2)if j==3 else (1,)):
                        rows.append(((depth,n,j,i),*normalize(d,[-a*t for t in z])))
            depth+=1;x=vact(x,M[0])
            assert depth<10
    L.extend(t for t in words(rows)if t[3])
    D,count=evaluate(L)
    assert not any(v for row in D.values()for v in row),D
    return count

def solve(N,ci,redo=False,custom=None):
    name=label(N,2,ci)
    rp=(results if custom is None else folder)/f'{name}_rows.json'
    if not redo and rp.exists():doc=json.loads(rp.read_text(encoding='utf-8'))
    else:
        counts,rows=stage(N,ci,redo=redo,custom=custom)
        data=reduce_t(rows)
        doc=dict(counts=counts,rows=[[i,j,k,list(map(str,p.coeffs()))]for (i,d,j),v in data.items()for k,p in v.items()])
        rp.write_text(json.dumps(doc,separators=(',',':'))+'\n',encoding='utf-8')
    T=project(doc['rows'],ci)
    log(name,'project',len(T))
    n0=endpoints(T)
    E,nw=evaluate(words(T))
    B=mult(constants()[-1],E.get(ci,[sy.S.Zero]*6))
    log(name,'exact',B)
    assert not any(v.free_symbols for v in B)
    A=dict(N=N,mode=2,c=ci,counts=doc['counts'],powers=list(range(-5,1)),b=B,numbers=[str(sy.N(v,25))for v in B],
           words=nw,endpoint_terms=n0,endpoint_residual=[])
    if custom is None:(results/f'{name}.json').write_text(json.dumps(A,indent=1,default=str)+'\n',encoding='utf-8')
    return A

if __name__=='__main__':
    N=int(sys.argv[1])
    for ci in (list(map(int,sys.argv[2:])) or [3,6,4,0,1,2]):solve(N,ci)
