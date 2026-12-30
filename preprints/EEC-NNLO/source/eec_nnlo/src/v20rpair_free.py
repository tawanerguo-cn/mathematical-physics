"""All-P trace reduction for the 23 unshifted hard supports.

P indexes U_P before the common outer convolution. Each hard-source
stencil has finite X-degree independent of P.
"""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
from v20rpair_schur import rays,source_rows,cancel,order,inner,powers,plus,Q,Poly
from v20rpair_det import units0
from v20rpair_orbit import canonical
from v20rpair_unshift import integrals,periods
from v20rpair_fast import build
from v20rvjet_rat import R,b,gamma,reg,combine
from v20input import results,colors
from collections import Counter,defaultdict
from functools import lru_cache
from math import comb,factorial,prod
from itertools import product
import sympy as sp
import json,gzip,sys,time
def allowed(E):
    W={z for z in E if z>=8}
    return W<={9,24,25} or W<={10,24,26}
@lru_cache(None)
def rows():
    W={}
    for i,c,l in rays():
        for E,w,col,y,v in source_rows(i,c,20):
            e,m=cancel(E,y)
            if 7 not in e and not (5 in e and 6 in e):continue
            if not allowed(e):continue
            e,m,_,_=canonical(e,m,(0,0,0),0)
            n0=4+sum(m[:3])-sum(t<8 for t in e)
            assert n0==20-w
            plus(W,(e,m,col,n0),v)
    return {k:v for k,v in W.items()if v}
def forbid(E,m):
    caps=[]
    for k,(i,j)in enumerate(order):
        use=any(((u<8)==(k<3))and (u>>i&1)and(u>>j&1)for u in E)
        caps.append(-1 if use else m[k])
    return tuple(caps)
@lru_cache(None)
def corrections(cap):
    # All X coefficients initially contain at least one absent hard chord.
    def ok(x):
        return all(d<0 or x[j+2]<=d for j,d in enumerate(cap))
    U=[Counter(),Counter()]
    for n,h,Z in units0():
        for e,u in Z.terms():
            t=(n,)+tuple(map(int,e[1:]))
            assert sum(v for v,c in zip(t[5:],cap[3:])if c>=0)
            if ok(t):U[h][t]+=int(u)
    low=(0,)*12
    C={(0,0):{low:1}}
    k=sum(z for z in cap[3:]if z>=0)
    for s in range(1,k+1):
        for i in range(s+1):
            l=s-i;j=int(i>0)
            V=C[i-j,l+j-1]
            M=Counter()
            for a,v in V.items():
                for z,w in U[j].items():
                    e=tuple(x+y for x,y in zip(a,z))
                    if ok(e):M[e]+=v*w
            C[i,l]={e:z for e,z in M.items()if z}
    return [(i,l,e[0],e[1],e[2:],q)for (i,l),M in C.items()for e,q in M.items()]
@lru_cache(None)
def partial(num,m,cap):
    V=[]
    for a in product(*(range(1+min(t,u))if c<0 else (u,)for t,u,c in zip(m,num,cap))):
        v=prod((-1)**x*comb(t,x)*comb(u,x)*factorial(x)for x,t,u in zip(a,m,num))
        if v:V.append((tuple(u-x for u,x in zip(num,a)),tuple(u-x for u,x in zip(m,a)),v))
    return V
@lru_cache(None)
def local(E,m):
    cap=forbid(E,m)
    L=defaultdict(Q)
    for i,l,d,t0,num,u in corrections(cap):
        I=i+l
        for U,Y,t in partial(num,m,cap):
            for k,j5,j6,X,c in inner(Y[:3]):
                j2=Y[5]+Y[8]
                for z in range(j2+1):
                    top=tuple(x+y for x,y in zip(U[:3],(z,X[1],X[2])))+U[3:]
                    for t1,t2,(D3,D5,D6,D7),hard,r in powers(E,top,(0,0,0)):
                        H=dict(hard)
                        assert set(H)<={1,2,8,9,10}
                        r0=1+sum(m[3:6])+t0-I+t1;r1=1+sum(m[6:9])-I+t2
                        w=-3-l-k-z+D3
                        g0=j5+Y[3]+Y[6]-H.get(1,0)
                        g1=j6+Y[4]+Y[7]-H.get(2,0)
                        h=1+I+Y[9]-H.get(8,0)
                        key=(i,l,d,i-2-Y[0],j2-z,r0,r1,w,g0,g1,h,D5,D6,D7,H.get(9,0),H.get(10,0))
                        L[key]+=Q(t*c*u*comb(j2,z))*r
    return {k:v for k,v in L.items()if v}
@lru_cache(None)
def choose(a,c,d):
    assert d>=0
    return prod((a-j+c*b for j in range(d)),start=R(1))/factorial(d)
@lru_cache(None)
def central(P,n0,K):
    i,l,d,q,z,r0,r1,w,g0,g1,h,D5,D6,D7,E,F=K
    if P<n0+d:return R(),(),None
    # The binomial here is the only factor of growing degree at fixed source.
    v=choose(P-4,-2,P-n0-d)*choose(2-P,-2,i)*choose(-3,-2,l)
    if z:v*=choose(P+q+z-1,2,z)*factorial(z)
    w+=P;g0+=P;g1+=P
    num=[(3,2),(r0,1),(r1,1),(-w,-1),(g0,3),(g1,3),(h,1)]
    den=[(1,1),(3,4),(r0+r1,2),(P,3),(1+i+l,1),(3+l,2)]
    core=None
    if not D7:
        assert D5 and D6
        for x,g,o in ((D5,g0,E),(D6,g1,F)):
            num+= [(x+w,1),(g-x-w,2)];den+=[(g,3)]
            if o:num.append((h+g-x-w-o,3));den.append((h+g-x-w,3))
    else:
        assert not D6 and not(E and F)
        T=D7+w
        C=g0+g1-w-T-D5
        if E:
            num+=[(T,1),(g0+h-E,4)]
            den+=[(T+D5,1),(g0+h,4)]
            core=(T+D5,C,g1,D5,T+D5,g0,E,g0+h)
        else:
            num+=[(g0-w-D5,2)]
            den+=[(g0-w,2)]
            if F:
                num+=[(g1+h-F,4)];den+=[(g1+h,4)]
                core=(T,C,0,0,0,g1,F,g1+h)
            else:
                num+=[(T,1),(C,4)];den+=[(T+C,5)]
    f,g=gamma(num,den)
    return v*f/(2*(1+b)),g,core
def tensor(P,only24=False):
    groups=defaultdict(lambda:defaultdict(R));masks=Counter();counts=Counter()
    for (E,m,c,n0),v in rows().items():
        if only24 and not all(z<8 or z==24 for z in E):continue
        masks[tuple(sorted(set(E)-{3}))]+=1
        if P<n0:continue
        for K,x in local(E,m).items():
            if P<n0+K[2]:continue
            f,g,core=central(P,n0,K)
            counts[c]+=1
            groups[c,int(bool(K[13]))][g,core]+=f*(v*x)
    print('N',P,'masks',len(masks),'raw',sum(masks.values()),'terms',counts,'angular',sum(map(len,groups.values())),flush=True)
    out={}
    for key,A in groups.items():
        B=defaultdict(R)
        for (g,core),x in A.items():
            if not x:continue
            if core is None:
                B[g,-1]+=x;continue
            T=integrals(*core)
            for j,q in enumerate(T):
                if q:B[g,j]+=x*q
        out[key]={k:v for k,v in B.items()if v}
    return out
def projected(data,cap=-2):
    W=periods()
    out={}
    for key,M in data.items():
        Q0=defaultdict(list)
        for (g,j),f in M.items():
            a=f.val()
            assert a>=cap-6,(key,j,a,f)
            if a>cap:continue
            reg0=reg(g)
            for i,z in f.series(0).items():
                for k in range(cap-i+1):
                    u=reg0[k]if j<0 else sum(reg0[v]*W[j][k-v]for v in range(k+1))
                    Q0[i+k].append(z*u)
        out[key]={k:sp.expand(sum(v))for k,v in Q0.items()if sp.expand(sum(v))}
        assert min(out[key],default=0)>=-6
    return out
def normalize(Y,n):
    out=defaultdict(lambda:defaultdict(list))
    g,k=gamma([(n,3),(3,4)],[(n+3,7)])
    for p,A in Y.items():
        if p>n:continue
        Z=(choose(-3,-4,n-p)*g).series(6);W=reg(k)
        R0=[sp.expand(sum(q*W[i-j]for j,q in Z.items()if j<=i))for i in range(7)]
        for key,D in A.items():
            for j,v in D.items():
                for h in range(-1-j):out[key][j+h].append(v*R0[h])
    return {key:{j:sp.expand(sum(z))for j,z in L.items()}for key,L in out.items()}
def snapshot(label,Y,A):
    obj={'support':label,'rows':len(rows()),'periods':periods(),'U':{},'A':{}}
    for name,D in zip(('U','A'),(Y,A)):
        for p,R0 in D.items():
            obj[name][p]={f'{colors[c]}.{d+4}':t for (c,d),t in R0.items()}
    (results/f'v20rpair_free_{label}.json').write_text(json.dumps(obj,indent=2,default=str)+'\n',encoding='utf8')
def run(only24=False,stop=5):
    T=time.time()
    Y={};A={}
    for n in range(1,stop+1):
        Z=tensor(n,only24);Y[n]=projected(Z);A[n]=normalize(Y,n)
        print('A',n,A[n],round(time.time()-T,2),flush=True)
        if only24 and n>=2:
            from v20rpair_m24 import old
            for c in (0,1,3):
                ref=old(c,n)
                for j in (1,3):
                    for k in range(-6,-1):
                        x=A[n].get((c,j//2),{}).get(k,0);y=ref.get(j,{}).get(k,0)
                        assert not sp.expand(x-y),(c,j,n,k,x,y)
    snapshot('m24'if only24 else 'all',Y,A)
if __name__=='__main__':
    if '--rational' in sys.argv or '--m24' in sys.argv:
        run('--m24' in sys.argv,int(sys.argv[1]))
    else:
        from v20rpair_fseries import run as fast
        fast(int(sys.argv[1]))
