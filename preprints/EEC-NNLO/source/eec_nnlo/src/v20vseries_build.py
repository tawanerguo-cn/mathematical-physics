"""Exact triangular connection reduction of the full VV to real fixed-letter words."""
from collections import defaultdict,Counter
from functools import lru_cache
from flint import fmpq_poly as Poly,fmpq
from hashlib import sha256
import gzip,json,time
import v20vv as vv
import v20vv_moment as m
from v20vseries_half import constants,ZNAMES
D=(10,8,8,2)
RES=vv.ROOT/'results'
SRC=RES/'v20vv_gpl.json.gz'
DST=RES/'v20vseries_words.json.gz'
FACT=dict(A=(('FAA',2),),B=(('FFA',-4),('FAA',2)),
          C=(('FFF',8),('FFA',-8),('FAA',2)),
          D=(('FAf',4),),E=(('FFf',-8),('FAf',4)),F=(('Fff',8),),S=(('S',1),))
@lru_cache(None)
def mon(a,b,c,d):
    assert all(x<=y for x,y in zip((a,b,c,d),D))
    u=Poly([0,1])
    return u**(10-a)*(u-1)**(8-b)*(u+1)**(8-c)*(1+u*u)**(2-d)
@lru_cache(None)
def mult(j):
    e,n,re,im=vv.archive()['coefficients'][j]
    p=mon(*e)/fmpq(n)
    return Poly(re)*p,Poly(im)*p

@lru_cache(None)
def letters(kind):
    """u-letters 0, u/(1-u^2), u/(1+u^2), i/(1+u^2)."""
    out={}
    for key,items in m.joint_edges(kind).items():
        a=defaultdict(lambda:[0]*5)
        for v,i,r,c in items:a[v,i][r]+=c
        row=[]
        for (v,i),(b,e,f,g,h)in a.items():
            assert e==f
            for l,c in enumerate((b,-e-f,g+h,g-h)):
                if c:row.append((v,i,l,c))
        out[key]=row
    return out

def source(kind,n,ch,rec,rational=mult):
    """Common denominator removed; purely imaginary seeds carried separately."""
    rhs=[defaultdict(Poly),defaultdict(Poly)]
    for a,row in enumerate(rec):
        for i,k,l,j in row:
            P=rational(j)
            for s in range(2):
                if P[s]:rhs[s][a,i,k,l]+=P[s]*(2 if a==3 else 1)
    return rhs

def emit(kind,s,rhs,out):
    A=letters(kind);C=constants(kind)
    def apply(t,q,j):
        if j==1:return t+q
        if j==-1:return t-q
        return t+q*j
    def visit(w,rhs,f):
        if not rhs:return
        sign=1 if f%4==0 else -1
        nxt=[defaultdict(Poly) for r in range(4)]
        for key,p in rhs.items():
            if not p:continue
            a,i,k,l=key
            if f%2==0 and key in C:
                for z,d in C[key].items():
                    v=(w,z)
                    out[v]=apply(out[v],p,sign*fmpq(d.numerator,d.denominator))
            for b,j,r,c in A[a,i]:
                v=b,j,k,l
                t=nxt[r]
                t[v]=apply(t[v],p,c)
        for r,t in enumerate(nxt):
            if t:visit(w+(r,),t,f+int(r==3))
    visit((),rhs,s)

def reduce(quiet=False,rows=None,rational=mult):
    st=time.perf_counter()
    total=defaultdict(lambda:defaultdict(Poly))
    for kind,n,ch,rec in vv.archive()['rows'] if rows is None else rows:
        p=defaultdict(Poly)
        for s,rhs in enumerate(source(kind,n,ch,rec,rational)):emit(kind,s,rhs,p)
        factors=([(ch,1)]if kind=='operator' else [('S',1)]if kind=='ggg' else FACT[ch])
        for col,f in factors:
            for v,t in p.items():
                if t:total[n,col][v]+=f*t
        if not quiet and (kind=='operator'or ch in ('S','ggg')):
            print(kind,n,ch,len(p),round(time.perf_counter()-st,3),flush=True)
    out={key:{t:p for t,p in v.items()if p} for key,v in total.items()}
    return out
def run():
    out=reduce()
    stats=[];rows=[]
    for k,v in out.items():
        extras=[(t,str(p))for t,p in v.items()if not isinstance(t[1],int)]
        parity=sum(any(p[i]for i in range(1-w.count(3)%2,len(p),2))for (w,z),p in v.items())
        assert not extras and not parity and all(0<=z<=3 for w,z in v)
        print(k,len(v),len(extras),parity,flush=True)
        stats.append([k,len(v),len(extras),parity])
        rows.append([*k,[[list(w),z,[str(c)for c in p.coeffs()]]for (w,z),p in sorted(v.items())]])
    data=dict(scope='CDR bare infrared VV, b=-eps, fixed letters. Numerators only.',
        powers=vv.POWERS,colors=vv.COLORS,denominator=D,constants=ZNAMES,
        sha256={p.name:sha256(p.read_bytes()).hexdigest()for p in (SRC,RES/'amplitude_angle.json')},
        stats=stats,rows=rows)
    DST.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    print('bytes',DST.stat().st_size)
if __name__=='__main__':run()
