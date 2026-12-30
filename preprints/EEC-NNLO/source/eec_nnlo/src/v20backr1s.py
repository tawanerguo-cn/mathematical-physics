"""Balanced RV, coefficient of (chi+2)^(-1) from the two soft-loop endpoints."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backm4_soft import (matched,read,encode,decode,bchoose,ratio,
                            plus,minus,times,R,Poly,Q,poch,b,results,colors)
from v20rvjet_rat import norm,gamma,combine,reg,ctx
from collections import Counter,defaultdict
from functools import lru_cache
from math import factorial as fac,comb
from sympy import expand
import time,json,sys
ctx.threads=1
def v(s=''):return tuple(s.count(t)for t in 'apBC')
o=v()
lead={j:v(t)for j,t in {3:'',5:'p',6:'a',9:'p',10:'a',12:'ap',7:'B',11:'C',13:'pB',14:'aC',15:'BC'}.items()}
rat={1:v(),4:v('a'),5:v('B'),2:v(),8:v('p'),10:v('C')}
def inc(j):
    # Relative to the degree-zero term; masks 5,10 are not cross-group chords.
    if j in (5,10):return []
    a=int(j&10==10)-int(j&6==6)
    p=int(j&5==5)-int(j&9==9)
    return [(v(x),k)for x,k in [('a',a),('p',p)]if k]

@lru_cache(None)
def ext(M,r,n7,n11):
    # (1-tau)^(r-2*b), (1+tau*(p-a)/B)^-n7, (1+tau*(a-p)/C)^-n11.
    D=defaultdict(Poly)
    for i in range(M+1 if n7 else 1):
        for j in range(M+1-i if n11 else 1):
            k=M-i-j
            t=bchoose(r,k)*((-1)**(k+i)*(comb(n7+i-1,i)if i else 1)*(comb(n11+j-1,j)if j else 1))
            for l in range(i+j+1):
                D[l,i+j-l,-i,-j]+=t*((-1)**l*comb(i+j,l))
    return tuple((k,q)for k,q in D.items()if q)

@lru_cache(None)
def corr(mask,M):
    n=len(mask)
    pairs=[(i,j,t,s)for i,g in enumerate(mask)if g&5
                    for j,y in enumerate(mask)if y&10
                    for t,s in inc(g+y)]
    def bump(w,*idx):return tuple(x+int(i in idx)for i,x in enumerate(w))
    K=Counter();U={(o,(0,)*n):Q(1)}
    for j in range(M+1):
        H=U
        for k in range(M-j):
            W=defaultdict(Q)
            for (t,w),x in H.items():
                for i in range(n):W[t,bump(w,i)]+=x
            H=W
        for (t,w),x in H.items():K[j,M-j,t,w]+=x
        if j<M:
            W=defaultdict(Q)
            for (t,w),x in U.items():
                for i,r,h,s in pairs:W[plus(t,h),bump(w,i,r)]-=x*Q(s,j+1)
            U=W
    return tuple((*key,x)for key,x in K.items()if x)

@lru_cache(30000)
def loop(mask,U,A):
    # z_5, z_10 linear masses are p and a respectively.
    u=sum(m for l,m in zip(mask,U)if l&5)-A
    w=sum(m for l,m in zip(mask,U)if l&10)-A
    m,t=U[mask.index(5)],U[mask.index(10)]
    q=ratio(u,w,m,t,sum(U)-A)
    r=(u,w,-w,-u)
    f=1
    for j,e in zip(mask,U):
        r=minus(r,times(rat[j],e))
        if j not in (5,10):f*=fac(e-1)
    return r,q*f

@lru_cache(20000)
def inner(mask,T,A,z,M):
    D=defaultdict(R)
    for j,k,e,w,sign in corr(mask,M):
        p=tuple(x+y+1 for x,y in zip(T,w))
        y,r=loop(mask,p,A+j)
        D[plus(y,e)]+=r*(bchoose(z,k)*sign)
    return tuple((i,q)for i,q in D.items()if q)

@lru_cache(None)
def single(a,B):return poch(1+a,-1)*poch(2-a-B,-3)/poch(3-B,-4)
@lru_cache(None)
def beta2(key):
    a,p,i,j=key
    return single(a,i)*single(p,j)

def process(row,rows,raw=False):
    i,r,j,c,p,E,N,edge,g=row
    mask=tuple(q^N[c]for k,q in enumerate(N)if k!=c)
    assert sorted(a for a in mask if a.bit_count()>=2)==[5,10]
    E=tuple(E)
    base=tuple(-sum(lead[j][q]for j in E)for q in range(4))
    D=defaultdict(lambda:defaultdict(Poly))
    for (col,k,A,m,v0),w in rows.items():
        if not w:continue
        h=plus(base,(m[3]+m[4]+m[5],m[1]+m[2]+m[5],0,0))
        U=v0[:c]+v0[c+1:]
        powH=2*A-len(N)-sum(v0)
        r=m[2]+m[3]-E.count(6)-E.count(9)
        for b0 in range(-k+1):
            facs=inner(mask,U,A,powH,b0)
            for e,s in ext(-k-b0,r,E.count(7),E.count(11)):
                h1=plus(h,e);q=w*s
                for x,fct in facs:
                    D[col][plus(x,h1),fct]+=q
    H=defaultdict(R)
    for col,T in D.items():
        for (key,a),q in T.items():
            if q:H[col,key]+=a*q
    if raw:return {k:q for k,q in H.items()if q}
    out=defaultdict(R)
    for (col,key),q in H.items():
        if q:out[col]+=beta2(key)*q
    return {k:q for k,q in out.items()if q}
def run(ids=()):
    start=time.monotonic()
    for i in sorted({v[0]for v in matched()if v[3]>=0}):
        if ids and i not in ids:continue
        dest=results/f'v20backr1s_{i}.json'
        if dest.exists():continue
        L=[]
        for row,rows in read(i):
            if row[3]<0:continue
            T=process(row,rows)
            L.append([row,[[c,encode(a)]for c,a in sorted(T.items())]])
        dest.write_text(json.dumps(L,separators=(',',':'))+'\n',encoding='utf8')
        print(i,len(L),round(time.monotonic()-start,1),flush=True)
        inner.cache_clear()
def prefactor():
    rr,G=norm()
    G=combine(G,gamma(((1,-1),)*4+((1,1),)+((1,-3),)*2,((1,-4),)*2)[1])
    return rr/b,G
def assemble():
    rr,G=prefactor()
    print('gamma',G)
    T=defaultdict(R);count=0;hist=Counter()
    for path in sorted(results.glob('v20backr1s_[0-9]*.json')):
        for row,vals in json.loads(path.read_text(encoding='utf8')):
            count+=1
            endpoint=int(row[4][2]==2)
            hist[endpoint,len(row[6])]+=1
            for c,q in vals:
                T[endpoint,c]+=decode(q)*rr
    assert count==193,count
    def scale(q):
        if not q:return {}
        assert q.val()>=-6
        A=q.series(0);C=reg(G)
        return {j:expand(sum(C[j-i]*x for i,x in A.items()if i<=j))for j in range(q.val(),1)}
    T0={c:T[0,c]+T[1,c]for c in range(7)}
    terms=[[c,j,str(q)]for c,x in sorted(T0.items())for j,q in scale(x).items()if q]
    data=dict(label='RV m=1, NLP, Res_(chi=-2), includes norm()/b',axes=count,
              common='exp(-3*EulerGamma*b)*cos(pi*b)*gamma(1-b)**4*gamma(1-3*b)**2/(gamma(1+b)*gamma(1-4*b)**2)',
              gamma=G,profile=sorted([t,n,x]for (t,n),x in hist.items()),
              rational=[[c,encode(x)]for c,x in sorted(T0.items())if x],
              endpoints=[[e,c,encode(x)]for (e,c),x in sorted(T.items())if x],terms=terms)
    print(json.dumps(data,ensure_ascii=False))
    (results/'v20backr1s.json').write_text(json.dumps(data,ensure_ascii=False,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    ids=list(map(int,sys.argv[1:]))
    run(ids)
    if not ids:assemble()

