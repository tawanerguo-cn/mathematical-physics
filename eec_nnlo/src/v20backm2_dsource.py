"""Separated collinear pairs of the m=3 raw fan, in projective loop variables."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(880)
from v20backr3_source import *
from math import factorial as fac,comb,prod
from itertools import combinations
from operator import add,sub
import gzip,json
from v20input import save_lines

def dest(label):
    t=results/'v20backm2_dp'/label
    t.parent.mkdir(exist_ok=True)
    return t

@lru_cache(None)
def geometry():
    D=defaultdict(list)
    for i,rr in plan().items():
        for j,(_,_,_,T,sw,A,X,*_)in enumerate(rr):
            if not T:D[sw,A,X].append((i,j))
    return sorted(D.items())

def vec(s=''):return tuple(s.count(k)for k in 'xyDEXY')
def vadd(a,b):return tuple(map(add,a,b))
def vsub(a,b):return tuple(map(sub,a,b))
def cmul(a,k):return tuple(x*k for x in a)
zero=vec()
# x, y, D, E, 1+x, 1+y.  Divide the two small masses by t.
lead={i:vec(s)for i,s in {3:'',5:'x',10:'y',12:'xy',7:'X',11:'Y',13:'xY',14:'yX',15:'XY'}.items()}
lead[6]=a=vsub(vec('D'),vec('x'))
lead[9]=q=vsub(vec('E'),vec('y'))

@lru_cache(None)
def inc(I):
    rec=[]
    if I&6==6:rec.append((1,a,1))
    if I&9==9:rec.append((1,q,1))
    if I&12==12:rec.extend([(1,vec('D'),1),(1,vec('E'),1),(1,zero,-1),(2,vadd(a,q),1)])
    return tuple(rec)

def mul(p,s,kmax):
    d=defaultdict(Q)
    for (l,h),w in p.items():
        for (k,u),t in s.items():
            if k+l<=kmax:d[l+k,vadd(h,u)]+=w*t
    return {k:v for k,v in d.items()if v}

@lru_cache(None)
def ext(E,z,m):
    base=tuple(-sum(lead[j][q]for j in E)for q in range(6))
    base=vadd(base,cmul(lead[12],z))
    p={(0,base):Q(1)}
    for j in (7,11,12,13,14):
        n=(z if j==12 else 0)-E.count(j)
        if not n or not m:continue
        v={(d,vsub(y,lead[j])):Q(c)for d,y,c in inc(j)}
        w=s={(0,zero):Q(1)}
        t=Q(1);s=defaultdict(Q,s)
        for k in range(1,m+1):
            t*=Q(n-k+1,k)
            if not t:break
            w=mul(w,v,m)
            for key,x in w.items():s[key]+=x*t
        p=mul(p,s,m)
    return tuple((l,h,c)for (l,h),c in p.items())

def build(ix):
    (sw,A,X),rm=geometry()[ix]
    D=defaultdict(P);count=0
    for i,j in rm:
        hdr,R=read(path(i))['rows'][j];E=tuple(hdr[7])
        assert 15 not in E
        for col,n,k,_,x,e,d,y,z,*mu in R:
            w=P(list(map(Q,mu.pop())));mu=tuple(mu)
            t=(x-d,y-e,d,e,0,0)
            for l,h,c in ext(E,z,-n):
                v=vadd(t,h)
                if not sw and v[3]>=0:continue
                D[col,n+l,k,mu,v]+=w*c
        count+=len(R)
    return count,{k:w for k,w in D.items()if w}

def raw(ix):return dest(f'pre_{ix}.jsonl.gz')
def records(ix):
    with gzip.open(raw(ix),'rt',encoding='utf8')as stream:
        for line in stream:
            c,n,k,mu,v,w=json.loads(line)
            yield c,n,k,tuple(mu),tuple(v),P(list(map(Q,w)))
def pre(lo=0,hi=100):
    now=time.perf_counter()
    for ix,((sw,A,X),rm)in enumerate(geometry()):
        if not lo<=ix<hi or raw(ix).exists():continue
        if any(not path(i).exists()for i,j in rm):continue
        count,D=build(ix)
        save_lines(raw(ix),([*k,list(map(str,w.coeffs()))]for k,w in D.items()))
        print(ix,sw,A,X,count,Counter(k[1]for k in D),round(usage()[1]),round(time.perf_counter()-now,2),flush=True)
        del D
if __name__=='__main__':pre(*map(int,sys.argv[1:]))
