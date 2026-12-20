"""Delta and eta shifted measurements for the mixed mirror terms of the single pole."""
from v20rfseven_guard import install
if __name__=='__main__':install(850)
from v20backrrone import *

@lru_cache(128)
def marked(free,m,p,rem):
    h,f,T=basis(free)[1][m]
    d=h+tuple(f[i]for i in masks(free))
    raw=[(u,minus(ext(w,free),d),n)for u,poly in T.items()if fits(u,rem)for w,n in poly.items()]
    init=mult(d,p);out=[((0,0),init,0,1)]
    term={((0,0),init):1}
    for i in range(1,sum(rem)+1):
        nextterm=Counter()
        for (a,v),n in term.items():
            for u,w,k in raw:
                z=plus(a,u)
                if fits(z,rem):nextterm[z,plus(v,w)]+=n*k
        term=nextterm
        if not term:break
        out.extend((a,v,i,n)for (a,v),n in term.items()if n)
    return tuple(out)

def expression(free,m,f,k,r0):
    rem=tuple(r0[j]for j in range(4)if j not in free)
    init=ext(Z[:6]+tuple(-r0[j]for j in free),free)
    U=Counter({mask(*e):v for e,v in zip(E,m)if v});U.subtract(f)
    V={((0,0),init):one}
    for i,n in U.items():
        if not n:continue
        A=parts(free,i,n,rem)
        C=defaultdict(P)
        for (d,v),q in V.items():
            for t,w,a in A:
                e=plus(d,t)
                if fits(e,rem):C[e,plus(v,w)]+=q*a
        V=C
    for (d,v),q in V.items():
        for t,w,p,y in marked(free,32,-k-1,rem):
            u=minus(minus(rem,d),t)
            if min(u)<0:continue
            for e,z,r,h in marked(free,33,-k-1,rem):
                if e==u:yield plus(v,plus(w,z)),p,r,q*y*h

def choose(k,j):
    x=one
    for i in range(j):x=x*(-k-1-i-2*b)/(i+1)
    return x
def create(free,k):
    T=defaultdict(P)
    for mir in (False,True):
        for z,f,m,r0,S in candidates(free,k,mir):
            for h,p,r,w in expression(free,m,f,k,r0):
                for col,num in S:T[col,h,p,r]+=w*num
    src=defaultdict(P);actual=defaultdict(P)
    for (col,h,p,r),w in T.items():
        if w:actual[col,h]+=w*choose(k,p)*choose(k,r)
    for col,rt,h,w in json.loads(path(free,k).read_text('utf8')):
        q=P(list(map(Q,w)));h=tuple(h)
        src[col,h]+=q
        if free==(0,3):
            x,y,z,g,l,t,u,v,c,a=h
            src[col,(z-v,y,x+u,t,l,g,v,u,a,c)]+=q
    assert all(src[key]==actual[key]for key in set(src)|set(actual)),(len(src),len(actual))
    print('matched',free,k,len(T),flush=True)
    out=[[c,h,p,r,coefficients(w)]for (c,h,p,r),w in T.items()if w]
    target=results/('v20backrrone_src%d%d_%d.json'%(*free,k))
    target.write_text(json.dumps(out,separators=(',',':'))+'\n',encoding='utf8')

if __name__=='__main__':
    for f in ((0,3),(0,2)):
        for k in (3,2):create(f,k)
