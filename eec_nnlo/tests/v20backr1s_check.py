"""Independent fixed-simplex check on balanced RV chi=-2, using X,Y directly."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backr1s import process,read,matched,Poly,Q,R,b,reg,gamma,ctx,results,decode
from functools import cache
from collections import Counter,defaultdict
from math import factorial
import json,time
def v(s):return tuple(s.count(k)for k in 'xyAB')
def add(*a):return tuple(map(sum,zip(*a)))
def mul(a,j):return tuple(x*j for x in a)
base={k:v(t)for k,t in {3:'AB',5:'Ay',6:'Bx',9:'Ay',10:'Bx',12:'xy',7:'B',11:'A',13:'y',14:'x',15:''}.items()}
weight={1:v('A'),4:v('x'),5:v(''),2:v('B'),8:v('y'),10:v('')}
def moments(mask,v0,n,s):
    # Integrate alpha_c=1-tau*sum(z), alpha_i=tau*z_i.
    # The four powers s refer to (X,Y,1-X,1-Y), not to a,p,B,C.
    w=tuple(i+1 for i in v0)
    u=sum(i for i,g in zip(w,mask)if g in(1,4,5))-n
    q=sum(w)-2*n-u
    i5=mask.index(5);i10=mask.index(10)
    ss=add(s,mul(v('Ay'),q),mul(v('Bx'),u),*(mul(weight[g],-i)for i,g in zip(w,mask)))
    x,y,A,B=ss
    fn=(( -u,-1),(-q,-1),(w[i5]+q,1),(w[i10]+u,1),(x+1,-1),(y+1,-1),(3+A,-3),(3+B,-3))
    dd=((sum(w)-n,1),(x+A+4,-4),(y+B+4,-4))
    r,G=gamma(fn,dd)
    assert G==tuple(4*(-1)**n+1+2*(-3)**n-2*(-4)**n for n in range(2,7))
    for a,i in zip(mask,w):
        if a not in(5,10):r*=factorial(i-1)
    return r
def coefficient(row,key):
    i,h,j,c,pm,E,N,edges,g=row
    mask=tuple(w^N[c]for k,w in enumerate(N)if k!=c)
    col,k,n,sp,nu=key
    m=tuple(nu[i]for i in range(len(N))if i!=c)
    count=Counter(dict(zip((3,5,9,6,10,12),sp)));count.subtract(E)
    main=add(*(mul(base[s],e)for s,e in count.items()))
    d=len(mask)
    def bump(*ix):return tuple(ix.count(j)for j in range(d))
    z=bump()
    def convolution(S,shifts,inc,coef):
        T=defaultdict(R)
        for seq,t in S.items():
            order,f,a,n0=seq
            u=coef(order)
            if not u:continue
            for v1,v2,sign in shifts:
                term=(order+1,add(f,v1),add(a,v2),n0+inc)
                T[term]+=sign*t*u
        return {l:q for l,q in T.items()if q}
    L=mask.index(5);R0=mask.index(10)
    def exp(S,shifts,c,inc=0):
        T=defaultdict(R);T.update(S)
        for j0 in range(-k):
            S=convolution({key:w for key,w in S.items()if key[0]<-k},shifts,inc,
                          lambda t:(c-j0)/(j0+1)if not inc else Q(-1,j0+1))
            for key,w in S.items():T[key]+=w
        return {l:q for l,q in T.items()if q}
    T={(0,main,m,n):R(1)}
    for r,t,u in ((7,'y','x'),(11,'x','y')):
        shifts=[(add(v(t),mul(base[r],-1)),z,1),(add(v(u),mul(base[r],-1)),z,-1)]
        T=exp(T,shifts,R(count[r]))
    T=exp(T,[(v(''),z,-1)],count[6]+count[9]-2*b)
    T=exp(T,[(v(''),bump(j),-1)for j in range(d)],R(nu[c]))
    # F=F0+tau*(F1-(A*Y*z5+B*X*z10)*sum(z)).
    W=[(v('Ay'),bump(L,j),-1)for j in range(d)]+[(v('Bx'),bump(R0,j),-1)for j in range(d)]
    for i0,m0 in enumerate(mask):
        for j0 in range(i0):
            mm=m0^mask[j0]
            for l in (5,6,9,10):
                if mm&l==l:W.append((base[l],bump(i0,j0),1 if l in(5,10)else -1))
    T=exp(T,W,None,1)
    return sum((x*moments(mask,e,a,f)for (l,f,e,a),x in T.items()if l==-k and x),R())

def test():
    n=0;count=Counter();t0=time.monotonic()
    for i in sorted({x[0]for x in matched()if x[3]>=0}):
        for row,T in read(i):
            if row[3]<0:continue
            idx={}
            for key,q in T.items():
                if q:idx.setdefault(key[1],key)
            for key in idx.values():
                col,k=key[:2]
                v1=coefficient(row,key)
                v2=process(row,{key:Poly([1])}).get(col,R())
                assert not (v1-v2),(row,key,v1,v2)
                n+=1;count[len(row[6]),k,int(bool(v1))]+=1
        if i%20==0:print(i,n,round(time.monotonic()-t0,1),flush=True)
    out={'checked':n,'coverage':sorted([*k,v]for k,v in count.items())}
    print(out)
    (results/'v20backr1s_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':test()

