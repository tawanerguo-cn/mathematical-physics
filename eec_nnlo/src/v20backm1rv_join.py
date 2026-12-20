"""Laurent extraction for hard-balanced X,Y subfaces."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_euler import *
import v20backm1rv_face as fc
from v20rvjet_rat import beta
import json,gzip,time
from math import factorial as fac

def blocks(end=1016):
    yield (0,40)
    for k in range(40,end,80):yield (k,min(k+80,end))
def grouped(end=1016,verbose=False):
    O=fc.fold(fc.merge(fc.read(i,j)for i,j in blocks(end)))
    D={}
    for (c,m,g),p,w in sorted(fc.clean(O)):
        u,y,i,j,r,f=p
        if verbose:
            q=[u+i+r+2,u+j+f+2]
            for side in (0,1):
                v=w.compose(1-fc.Y,fc.t if not side else 1-fc.t,fc.B)
                q[side]+=min(int(a[0]+a[1])for a,h in v.terms())
            print(c,m,p,len(w),q,flush=True)
        den=P(list(map(Q,g)))
        rows=defaultdict(dict)
        for (x,a,k),v in w.terms():
            rows[int(x),int(a)][int(k)]=v
        for (x,a),poly in rows.items():
            d=P([poly.get(l,0)for l in range(max(poly)+1)])
            put(D,(c,m,(u,y+x,i+a,j,r,f)),R(d,den))
    return {k:v for k,v in D.items()if v}

@cache
def choose(i,h,j):
    x=R(1)
    for k in range(j):x*=(i-k+h*b)/(k+1)
    return x
def ternary(n):
    for i in range(n+1):
        for j in range(n-i+1):yield i,j,n-i-j
def cuts(p,m):
    d,y,i,j,c,f=p
    D,Y,I,J,C,F=S[m]
    if y<0 and not Y:
        for w,r,v in ternary(-y-1):
            q=choose(d,D,w)*choose(c,C,r)*choose(f,F,v)*((-1)**(w+r+v))
            if q:yield 'xy',(i+v,I,1,j+r,J,1),q/2
    for ii,jj,cc,ff,II,JJ,CC,FF in ((i,j,c,f,I,J,C,F),(j,i,f,c,J,I,F,C)):
        if ii>=0 or II:continue
        for w,r,v in ternary(-ii-1):
            q=choose(jj,JJ,w)*choose(cc,CC,r)*choose(ff,FF,v)*((-1)**(w+v))
            if q:yield 'xt',(y+r+v,Y,1,d+cc-r,D+CC,2),q
def pairtab(D):
    O={}
    for (c,m,p),q in D.items():
        for tag,spec,r in cuts(p,m):put(O,(tag,c,spec),r*q)
    return {k:v for k,v in O.items()if v}
def joint(tab,z,hi):
    V={}
    for (tag,c,(a,i,r,d,j,q)),w in tab.items():
        t,g=beta((1+a,i+z*r),(1+d,j+z*q))
        put(V,(tag,c,g),w*t)
    out=defaultdict(lambda:s.S.Zero)
    for (tag,c,g),x in V.items():
        if x.val()>hi:continue
        for p,v in x.series(hi).items():
            for j in range(hi+1-p):
                if reg(g)[j]:out[(tag,c),p+j]+=v*reg(g)[j]
    return phase(out,hi)
def interp(samples,deg):
    # R(z) has all poles removed by D. Its regular part at infinity has
    # z-degree <=p+3 for single faces and p+4 for intersections before /z.
    z=s.Symbol("z")
    M=s.prod((z*slope+offset)**order for slope,offset,order in deg)
    d=s.degree(M,z)
    keys=sorted(set().union(*(V.keys()for V in samples.values())))
    A=defaultdict(lambda:s.S.Zero)
    pairs=len(deg)==3
    for key in keys:
        c,p=key
        k=p+(4 if pairs else 3)+d
        assert k<len(samples)-1,(d,p,k,len(samples))
        if not any(row.get(key)for row in samples.values()):continue
        X=tuple(sorted(samples))[:k+1]
        fs=[s.expand(samples[t].get(key,0)*M.subs(z,t))for t in X]
        P=sum(f*s.prod((z-t)/(a-t)for t in X if a!=t)for a,f in zip(X,fs))
        for t in set(samples)-set(X):
            assert not s.expand(P.subs(z,t)-M.subs(z,t)*samples[t].get(key,0)),(key,t)
        off=1 if pairs else 2
        K=M/z**off
        inv=s.series(1/K,z,0,3).removeO()
        T=s.expand(P*inv)
        for j in range(3):
            if (q:=T.coeff(z,j)):A[c,p,j-off]=q
    return A
def single(raw,chi,hi):
    return evaluate(project(raw,chi),hi)
def digest(D):return [[c,p,str(x)]for (c,p),x in sorted(D.items())if x]
def prep(hi=-1):
    start=time.monotonic()
    raw=grouped(verbose=True)
    print('raw',len(raw),flush=True)
    cuts=pairtab(raw)
    print('pairs',len(cuts),flush=True)
    for t in range(1,13):
        fn=fc.DST/f'sample_{hi}_{t}.json'
        if fn.exists():continue
        H=single(raw,t,hi+1);I=joint(cuts,t,hi+2)
        fn.write_text(json.dumps(dict(chi=t,hi=hi,single=digest(H),joint=digest(I)),indent=1)+'\n',encoding='utf8')
        print(t,len(H),len(I),round(time.monotonic()-start,3),flush=True)
def read(hi,n=12):
    A={};B={}
    for t in range(1,n+1):
        obj=json.loads((fc.DST/f'sample_{hi}_{t}.json').read_text(encoding='utf8'))
        A[t]={(c,p):s.sympify(w)for c,p,w in obj['single']}
        B[t]={(tuple(c),p):s.sympify(w)for c,p,w in obj['joint']}
    return A,B
if __name__=='__main__':
    import sys
    if len(sys.argv)>1 and sys.argv[1]=='show':grouped(verbose=True)
    else:prep()
