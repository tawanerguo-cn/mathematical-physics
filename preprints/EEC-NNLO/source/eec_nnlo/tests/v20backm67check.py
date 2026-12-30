"""Independent integer-b Taylor check of the one-ray adjoint source algorithm."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(900)
from v20backm67exact import *
from v20backm67lead import read_part
from v20backrv_jet import zero
from math import comb
def choose(a,j):
    return comb(a,j)if a>=0 else (-1)**j*comb(j-1-a,j)
def multiply(L,R):
    C=Counter()
    for j,x in L.items():
        for k,y in R.items():C[j+k]+=x*y
    return {i:q for i,q in C.items()if q}
def plus(A,B):return tuple(u+v for u,v in zip(A,B))
def le(a,b):return all(q<=v for q,v in zip(a,b))
def direct(f,v,rows,n,b,Y):
    # Expand first in the tenors of D and K and then in tau. No (m,t)-jet recurrence.
    grad=[];terms=[]
    for T in f.s:
        a=min(sum(int(r)*int(j)for r,j in zip(m,v))for m,c in T[f.zero].terms())
        grad.append(a)
        L={}
        for w,p in T.items():
            Z=Counter()
            for m,q in p.terms():
                r=sum(int(i0)*int(j)for i0,j in zip(m,v))-a
                Z[r]+=int(q)*prod(t**int(u)for t,u in zip(Y,m))
            L[w]=Z
        terms.append(L)
    count=0
    def norm(p):return {i:Q(v,p[0])for i,v in p.items()if i}
    @lru_cache(None)
    def jet(k,h,depth):
        P=terms[k][zero];U=norm(P)
        T={0:Q(1)};A=Counter()
        for j in range(depth+1):
            a=choose(h,j)
            for l,y in T.items():
                if l<=depth:A[l]+=y*a
            T={l:y for l,y in multiply(T,U).items()if l<=depth}
        return A
    @lru_cache(None)
    def layer(M,r):
        if r==0:return {0:1}if not any(M)else {}
        U=Counter()
        for q,p in terms[3].items():
            if not any(q)or not le(q,M):continue
            T=layer(tuple(i-j for i,j in zip(M,q)),r-1)
            if T:U.update(multiply(T,p))
        return U
    @lru_cache(None)
    def response(m,t,ell):
        normK=terms[3][zero][0];normH=terms[4][zero][0]
        value=Q(0)
        for d in range(m[-1]+1):
            M=(*m[:-1],m[-1]-d)
            for j in range(sum(M)+1):
                p=layer(M,j)
                if not p:continue
                for _ in range(d):p=multiply(p,terms[2][(0,0,0,0,0,1)])
                depth=t-min(p)
                if depth<0:continue
                q={0:Q(1)}
                for axis,h in enumerate((0,-3-4*b,2+b-d,-3-2*b-j,-f.power[-1]-ell-2*b)):
                    q={g:h for g,h in multiply(q,jet(axis,h,depth)).items()if g<=depth}
                value+=sum(z*q.get(t-g,0)for g,z in p.items())*Q(choose(2+b,d)*choose(-3-2*b,j),normK**j)
        return value*Q((-1)**sum(m)*prod(factorial(t)for t in m),normH**ell*f.normalizer)
    E=(1,3+n,*f.base[2:]);target=-sum(int(a)*int(v0)for a,v0 in zip(E,v))+sum(p*h for p,h in zip(f.power,grad))
    out=Counter()
    for c,r,m,u,ell,a in rows:
        t=target-sum(int(w)*h for w,h in zip(v[-len(u):],u))+ell*grad[4]
        d=prod(w**h for w,h in zip(Y[-len(u):],u))
        out[c]+=a*b**r*d*response(m,t,ell)
    factor=Q(prod(w**t for w,t in zip(Y,E)),prod(terms[j][zero][0]**f.power[j]for j in (0,1,3)))
    factor*=Q(terms[4][zero][0])**(-f.power[4])
    for c in out:out[c]*=factor
    jet.cache_clear();response.cache_clear();layer.cache_clear()
    return out
def test(ids):
    start=time.perf_counter();stats=Counter();done=[];levels=Counter()
    for i,j,m,l,L in iterate():
        if i not in ids:continue
        f,V=mfamily('RV',i)
        for n in range(l,1):
            x=tuple(1 if h==1 else (h+2)%5+1 for h in range(f.n))
            cols,P,R=push(f,V,j,L,n,100)
            b=1+(i+j)%3
            A=direct(f,V[j],L,n,b,x)
            w=tuple(x[h]for h in cols);den=[p(*w)for p in P]
            U=Counter()
            for (c,g),(p,exp)in R.items():
                U[c]+=b**g*p(*w)*prod(y**h for y,h in zip(den,exp))
            assert A==U,(i,j,n,b,A,U)
            stats[m,n]+=1;levels[b]+=1
            done.append([i,j,n,b,[[c,str(u)]for c,u in sorted(U.items())if u]])
        if len(done)%20==0:print(len(done),i,stats,round(time.perf_counter()-start,2),flush=True)
    return dict(tests=done,by_b=levels,counts=[[*k,w]for k,w in sorted(stats.items())])
if __name__=='__main__':
    ids={23,33,37,51,77,88,92,121,183,187,231,233,239,243,244,288,335,453,524,526,527,639,651,656,657,708,763,765,844,923}
    obj=test(ids)
    save('_check',obj)
    print(len(obj['tests']),obj['counts'])
