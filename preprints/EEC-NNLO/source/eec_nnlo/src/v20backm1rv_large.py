"""Fast projected CDR tree moments through sigma^0."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
import v20backm1rv_catani as C
from v20backm1rv_moment import *
from v20backm1rv_fast import shifted
import time,json
G0=C.G0
@cache
def vr(rates,w):
    return [(key,shifted(x,1,5))for key,x in euler(rates,w).items()]
@cache
def tr(rates,t,h,c,f):
    return [(key,shifted(x,1,5))for key,x in angular(rates,t,h,c,f).items()]
def fast(z,hi=0):
    start=time.monotonic()
    rows=defaultdict(lambda:defaultdict(Q));out=defaultdict(P)
    for (m,c,j,p),v in C.sources().items():
        if z<0:
            if m!=-1:continue
            r=RATES
        elif m==-1:continue
        else:r=plus(RATES,masks({MASK[m]:z}))
        rows[p,r][c,j]+=v/2
        rows[flip(p),flip(r)][c,j]+=v/2
    print('input',z,len(rows),round(time.monotonic()-start,3),flush=True)
    for ((x,y,a,d,t,h,c,f),(X,Y,A,D,T,H,_,__)),coeff in rows.items():
        va=(A+D,Y,X)
        Ts=tr((T,H),t,h,c,f)
        r=defaultdict(P)
        for (i,l,k),w in vr(va,(a+d+c+f+1,y,x)):
            for (ta,j,m,n,g),q in Ts:
                s=w.mul_low(q,4+hi)
                if s:r[ta,2*i+j,a+l+m,k+n,g]+=s
        for (ta,i,p,q,g),w in r.items():
            if not w:continue
            for col,x in coeff.items():
                if x:out[col,(va,ta,A),i,p,q,g]+=x*w
    D=defaultdict(P)
    for (col,system,i,u,h,g),w in out.items():
        if not w:continue
        for a,n,t in pf((u,h,g)):
            D[col,system,i,a,n,G0]+=w*t
    D={k:R(v,U**2)for k,v in D.items()if v}
    print('Gauss',z,len(D),round(time.monotonic()-start,2),flush=True)
    V=value(D,hi)
    print('large',z,len(V),round(time.monotonic()-start,2),flush=True)
    return [[c,j,p,str(w)]for ((c,j),p),w in sorted(V.items())]
def main():
    C.calc=fast
    C.save()
def high():
    def get(i):
        fn=C.DST/f'cat_one_{i}.json'
        if not fn.exists():
            fn.write_text(json.dumps(fast(i,1),indent=1)+'\n',encoding='utf8')
        tab={(c,j,p):s.sympify(w)for c,j,p,w in json.loads(fn.read_text(encoding='utf8'))}
        if i<7:assert C.sample(i)=={k:v for k,v in tab.items()if k[-1]<=0}
        return tab
    Z=get(-1);V={i:get(i)for i in range(8)}
    D=C.answer(V,Z)
    for c in range(7):
        D[c,-1,1]=s.expand(-C.mono(c,1,Z,0))
        D[c,-1,0]=s.expand(C.mono(c,0,Z,0)-C.mono(c,0,Z,1)+C.coll(c,0,Z)-C.slope(c,1,Z,V))
    rows=[[c,p,q,str(w)]for (c,p,q),w in sorted(D.items())if w]
    (results/'v20backm1rv_catani1.json').write_text(json.dumps(dict(scope='large-chi, b^p chi^q, fixed-momentum poles',terms=rows),indent=1)+'\n',encoding='utf8')
    print([v for v in rows if v[1]==-1])
if __name__=='__main__':
    import sys
    if '--one'in sys.argv:high()
    else:main()
