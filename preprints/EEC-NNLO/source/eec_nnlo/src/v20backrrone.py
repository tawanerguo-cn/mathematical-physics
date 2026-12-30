"""Tensor on a pair of unsaturated rapidity gaps, including either endpoint orientation."""
from v20rfseven_guard import install
if __name__=='__main__':install(875)
from v20backrad_three import E,L,K,deg,DD,shift,mask,ends,getlines,Q,P,one,b,Counter,defaultdict,results,json,cache,lru_cache,np,time
from math import gcd
import sys
Z=(0,)*8
def vec(i):return tuple(int(i==j)for j in range(8))
def x(i):return vec(i-1)if 0<i<4 else Z
def g(i,j):return vec(3+K.index((i,j)))
def plus(a,b):return tuple(i+j for i,j in zip(a,b))
def minus(a,b):return tuple(i-j for i,j in zip(a,b))
def mult(a,k):return tuple(i*k for i in a)
def fits(a,b):return a[0]<=b[0]and a[1]<=b[1]

def raw(free,m):
    frozen=[u for u in range(4)if u not in free]
    if m in (32,33):
        use=[(i,4)for i in range(4)]if m==32 else [(0,j)for j in range(1,5)]
        l,h=0,4
    else:
        l,h=ends(m)
        use=[(i,j)for i,j in E if mask(i,j)&m==mask(i,j)]
    d0=deg(l,h)
    T=defaultdict(Counter)
    for i,j in use:
        a=minus(deg(i,j),d0)
        for n in range(3 if i and j<4 else 1):
            v=tuple(q+n*int(i<=k<j)for k,q in enumerate(a))
            d=tuple(v[k]for k in frozen)
            w=x(j)if n==0 else x(i)if n==2 else g(i,j)
            u=w[:6]+tuple(v[k]for k in free)
            T[d][u]+=(-1)**n
    return T

@cache
def basis(free):
    from flint import fmpq_mpoly_ctx as Ctx
    R=Ctx.get(('X','Y','Z','g12','g13','g23','l','r'))
    ans={};names={};facs={}
    for m in range(3,34):
        if m<32 and m.bit_count()<2:continue
        T=raw(free,m);lead=R.from_dict(T.pop((0,0)))
        u,v=lead.factor()
        assert u==1
        mono=Z;f=Counter()
        for p,k in v:
            if len(p)==1:
                assert p.leading_coefficient()==1
                mono=plus(mono,mult(tuple(map(int,next(iter(p.terms()))[0])),int(k)))
            else:
                name=names.setdefault(str(p),m)
                assert name not in facs or facs[name]==str(p),(m,p,facs)
                facs[name]=str(p);f[name]+=int(k)
        ans[m]=mono,f,T
    return facs,ans

def print_basis():
    for key in ((0,1),(1,2),(0,2),(0,3)):
        facs,ans=basis(key)
        print(key,facs)
        for m,(h,f,T)in ans.items():
            if f:print(m,h,dict(f))

if __name__=='__main__'and '--basis'in sys.argv:print_basis()

@cache
def masks(free):return tuple(sorted(basis(free)[0]))

def ext(w,free):return w+(0,)*len(masks(free))

@lru_cache(8192)
def parts(free,m,p,rem):
    h,f,T=basis(free)[1][m]
    d=h+tuple(f[i]for i in masks(free))
    raw=[(u,minus(ext(w,free),d),n)for u,poly in T.items()if fits(u,rem)for w,n in poly.items()]
    init=mult(d,p)
    if not raw:return (((0,0),init,one),)
    out=[((0,0),init,one)]
    term={((0,0),init):1}
    expo=p-2*b if m>=32 else P([p])
    coef=one
    for i in range(1,sum(rem)+1):
        coef=coef*(expo+1-i)/i
        if not coef:break
        nextterm=Counter()
        for (d,v),n in term.items():
            for u,w,a in raw:
                z=plus(d,u)
                if fits(z,rem):nextterm[z,plus(v,w)]+=n*a
        term=nextterm
        if not term:break
        out.extend((d,v,n*coef)for (d,v),n in term.items()if n)
    return tuple(out)

def candidates(free,order,mirror=False):
    frozen=[k for k in range(4)if k not in free]
    for i,(e,R)in enumerate(getlines('RR')):
        terms=tuple(dict.fromkeys(row[2]for row in R))
        m=np.frombuffer(''.join(terms).encode(),dtype=np.uint8).reshape(-1,10).astype(np.int16)-48
        src=None
        for z in L:
            if any(z[j-1]>z[j] for j in free if j in (1,2)):continue
            a,f=shift(e,z,mirror)
            tab=m[:,a]
            rest=np.array([deg(*ends(j))for j in f]).sum(0)-order-tab@DD
            hits=np.flatnonzero((rest[:,frozen]>=0).all(axis=1))
            if not len(hits):continue
            if src is None:
                V=defaultdict(lambda:P([]))
                for col,j,t,num,den in R:V[t,col]+=P([0]*j+[Q(num,den)])
                src=defaultdict(list)
                for (t,col),p in V.items():src[t].append((col,p))
            for j in hits:
                yield z,f,tuple(map(int,tab[j])),tuple(map(int,rest[j])),src[terms[j]]

def tensor(free,m,f,order,r0):
    rem=tuple(r0[k]for k in range(4)if k not in free)
    init=ext(Z[:6]+tuple(-r0[k]for k in free),free)
    U=Counter({mask(*e):v for e,v in zip(E,m)if v})
    U.subtract(f);U.update({32:-order-1,33:-order-1})
    A={((0,0),init):one}
    for I,k in U.items():
        if not k:continue
        B=parts(free,I,k,rem)
        C=defaultdict(lambda:P([]))
        for (d,v),n in A.items():
            for t,w,h in B:
                e=plus(d,t)
                if fits(e,rem):C[e,plus(v,w)]+=n*h
        A=C
    return {h:q for (d,h),q in A.items()if d==rem and q}

def ratio(free,z):
    w,u,v=(2**(j-2)for j in z)
    t=(w,u-w,v-u,-v)
    a,h=t[free[1]],-t[free[0]]
    d=gcd(a,h)*(1 if a>0 else -1)
    return a//d,h//d

def collect(free,order,mirror=False):
    t0=time.time()
    A=defaultdict(lambda:P([]))
    n=0
    for z,f,m,r0,S in candidates(free,order,mirror):
        n+=1
        rt=ratio(free,z)
        for h,q in tensor(free,m,f,order,r0).items():
            for col,p in S:A[col,rt,h]+=q*p
    T={key:p for key,p in A.items()if p}
    print('collected',free,order,mirror,n,len(T),round(time.time()-t0,2),flush=True)
    return T

def coefficients(p):return list(map(str,p.coeffs()))
def path(free,order):return results/('v20backrrone_%d%d_%d.json'%(*free,order))
def generate(free,order):
    U=collect(free,order)
    if free in ((0,1),(0,2)):
        W=collect(free,order,True)
        (results/f'v20backrrone_mirror_{free[1]}_{order}.json').write_text(json.dumps(
          [[col,rt,h,coefficients(q)]for (col,rt,h),q in sorted(W.items())],separators=(',',':'))+'\n',encoding='utf8')
        for key,p in W.items():U[key]=U.get(key,0)+p
    out=[]
    for (col,rt,h),p in sorted(U.items()):
        if not p:continue
        d=dict(zip(masks(free),h[8:]))
        if free==(1,2):
            assert rt==(2,-1)
            w=[[i,j]for i,j in sorted(d.items())if j]
            out.append([col,h[:8],w,coefficients(p)])
        elif free==(0,1):
            assert rt in ((1,-1),(3,-1))
            a=h[:8]+tuple(d[j]for j in (11,13,14,15,7,6))
            out.append([col,rt,a,coefficients(p)])
        else:out.append([col,rt,h,coefficients(p)])
    file=path(free,order)
    file.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')
    print(file.name,len(out),flush=True)
    return out

if __name__=='__main__'and '--basis'not in sys.argv:
    for name in sys.argv[1:]or ('12','01','02','03'):
        for order in (2,3):generate(tuple(map(int,name)),order)
