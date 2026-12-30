"""Open dz RR and bare RV poles in b=-epsilon, y=1-z. No contacts."""
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import gzip,json
from flint import fmpq as Q,fmpq_poly as P
import numpy as np
from mpmath import mp
import v20backvv as vv
import v20backuv as uv
from v20backpole_three import projected,RES,WORDS
BASIS=uv.BASIS
COLORS=vv.COLORS
POWERS=(-4,-3,-2,-1)
WCACHE=RES/'v20backuv_w.json'
CACHE=RES/'v20backpole.json.gz'
def clean(row):return {s:p for s,p in row.items()if p}
def add(*rows,top=-1):
    t=defaultdict(P)
    for a,r in rows:
        for s,p in r.items():
            if s[0]<=top:t[s]+=a*p
    return clean(t)
def polesum(V,T):
    # (2F+2N)G+4F Q with G=F^2 G_F+FN G_A, Q=Ff D_q+F(F-N/2)E_0.
    D=defaultdict(P)
    A={'G_F':(2,2,0,0),'G_A':(0,2,2,0),'D_q':(0,0,0,4),'E_0':(4,-2,0,0)}
    for (b,c,k,j),p in T.items():
        if b>0:continue
        for u,i in zip(COLORS,A[c]):
            if i:D[b-2,u,k,j]+=i*p
    return add((1,V['local']),(-1,D),top=-2)
def times(j,l):
    if j==0:return l
    if l==0:return j
    if j==l==1:return 3
    if {j,l}=={1,2}:return 5
    raise ArithmeticError((j,l))
def gamma_product(T,coeffs):
    o=defaultdict(P)
    for (b,c,k,j),p in T.items():
        for h,g in enumerate(coeffs):
            if h+b>=0:break
            for l,q in g.items():
                if q:o[h+b,c,k,times(j,l)]+=p*q
    return clean(o)
PHASE=[{0:1},{0:-3},{0:7,1:Q(-3,2)},{0:-15,1:Q(9,2),2:Q(7,3)}]
UNPHASE=[{0:1},{0:3},{0:2,1:Q(3,2)},{1:Q(9,2),2:Q(-7,3)}]
RATES=[
    [{0:-3},{0:13,1:-12},{0:-52,1:Q(27,2),2:Q(112,3)}],
    [{0:Q(-11,3)},{0:Q(134,9),1:-12},{0:Q(-1616,27),1:Q(33,2),2:Q(112,3)}],
    [{0:Q(4,3)},{0:Q(-46,9)},{0:Q(562,27),1:-6}]]
def collinear(T):
    A={'G_F':[(0,0,1),(1,1,1),(3,2,1)],'G_A':[(1,0,1),(2,1,1),(4,2,1)],
        'D_q':[(3,0,2)],'E_0':[(0,0,2),(1,0,-1)]}
    o=defaultdict(P)
    for (b,c,k,j),p in T.items():
        for i,r,f in A[c]:
            for h,g in enumerate(RATES[r]):
                if h+b>0:break
                for l,q in g.items():o[h+b-1,COLORS[i],k,times(j,l)]+=f*q*p
    return clean(o)
def solve_low(nmax):
    V=projected(nmax)
    T=uv.table(nmax,tree=True)
    U=uv.assemble(T)
    c=collinear(T)
    rv=polesum(V,T)
    insert=add((1,V['rv3']),(-1,rv),(-1,U),top=-2)
    rr=add((1,V['rr3']),(1,insert),top=-2)
    W=gamma_product(add((1,insert),(-1,c),top=-2),UNPHASE)
    W=add((1,W),top=-2)
    assert not add((1,gamma_product(W,PHASE)),(1,c),(-1,insert),top=-2)
    R={'RR':rr,'RV':rv,'UV':add((1,U),top=-2),'VV':add((1,vv.table(nmax)),top=-2)}
    assert not add(*[(1,r)for r in R.values()])
    assert all(t[1]not in ('S','Fff')for t in W)
    return R,W,(V,U,c)
def raw_w(rows,nmax):
    # Unlike ordinary T4, W has its own six labelled colour channels.
    T=defaultdict(lambda:[Q(0)]*(nmax+2))
    for b,c,n,k,j,q in rows:
        if n<=nmax:
            assert n>=-1 and b in range(4)and c in COLORS
            T[b-4,c,k,j][n+1]+=Q(q)
    return clean({t:P(v)for t,v in T.items()})
def solve(nmax,rows):
    low,W,(V,U,c)=solve_low(nmax)
    w=raw_w(rows,nmax)
    diff=add((1,W),(-1,w),top=-2)
    if diff:raise ArithmeticError(('W cross-check',diff))
    insert=add((1,gamma_product(w,PHASE)),(1,c))
    rr=add((1,V['rr3']),(1,insert))
    rv=add((1,V['rv3']),(-1,insert),(-1,U))
    R={'RR':rr,'RV':rv,'UV':add((1,U)),'VV':add((1,vv.table(nmax)))}
    assert not add(*[(1,r)for r in R.values()])
    assert all(not add((1,a),(-1,low[k]),top=-2)for k,a in R.items())
    assert all(c!='Fff' for b,c,k,j in rr)
    return R
def pack(R):
    return [[a,*k,list(map(str,v.coeffs()))]for a,r in R.items()for k,v in sorted(r.items())if v]
def small(R,N=1):
    r={}
    for a,row in R.items():
        for (b,c,k,j),p in sorted(row.items()):
            for n in range(-1,N+1):
                if (v:=p[n+1]):r.setdefault(a,{}).setdefault(c,{}).setdefault(b,{}).setdefault(n,{}).setdefault(k,{})[j]=str(v)
    return r
def write(path,R,nmax,top,orig):
    data=dict(scope='CDR a_s=alpha_s(Q)/(2pi), Born-normalized open dz, y=1-z, b=-epsilon. RV bare, UV separate, VV renormalized. No contact terms.',
        format='Each [cut,b,color,k,j,poly] contributes poly[n+1] y^n log(y)^k basis[j]. Missing terms inside the stated ranges vanish.',
        powers=list(range(-4,top+1)),nmin=-1,nmax=nmax,basis=BASIS,colors=COLORS,
        sha256={i.name:sha256(i.read_bytes()).hexdigest()for i in orig},rows=pack(R))
    path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
    short=path.with_suffix('')
    data.pop('rows')
    data.update(format='Nonzero coefficients by cut, color, b exponent, n, log power, basis index.',nmax=min(nmax,1),cuts=small(R,min(nmax,1)))
    short.write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print(path.name,nmax,top,len(pack(R)),path.stat().st_size,flush=True)
def save_low(nmax=32):
    R,W,_=solve_low(nmax)
    write(RES/'v20backpole_low.json.gz',R,nmax,-2,[WORDS,uv.CACHE,vv.CACHE])
    e=[[b+4,c,n,k,j,str(p[n+1])]for (b,c,k,j),p in sorted(W.items())for n in range(-1,nmax+1)if p[n+1]]
    (RES/'v20backpole_wcheck.json').write_text(json.dumps(dict(scope='W before P/b^2. Order 0..2 from the independent projection.',nmax=nmax,rows=e),separators=(',',':'))+'\n',encoding='utf8')
    return R
def insertion(nmax):
    for p in [WCACHE,*sorted(RES.glob('v20backuv_w[0-9]*.json'))]:
        if not p.exists():continue
        r=json.loads(p.read_text(encoding='utf8'))
        if r['nmax']<nmax or r['bmax']<3:continue
        assert all(sha256((RES/n).read_bytes()).hexdigest()==v for n,v in r['sources'].items())
        assert tuple(r['basis'])==BASIS
        return p,r['rows']
    raise ValueError(f'run python src/v20backuv_w.py {nmax} first')
def save(nmax):
    src,w=insertion(nmax)
    R=solve(nmax,w)
    write(CACHE,R,nmax,-1,[WORDS,uv.CACHE,vv.CACHE,src])
    return R
def table(nmax=0,*,top=-1):
    if nmax< -1 or top not in (-2,-1):raise ValueError((nmax,top))
    p=CACHE if top==-1 else RES/'v20backpole_low.json.gz'
    if p.exists():
        t=json.loads(gzip.decompress(p.read_bytes()))
        if nmax<=t['nmax']:
            a={c:{}for c in ('RR','RV','UV','VV')}
            for c,b,k,h,j,v in t['rows']:
                q=P([Q(x)for x in v[:nmax+2]])
                if q:a[c][b,k,h,j]=q
            return a
    if top==-2:return solve_low(nmax)[0]
    _,h=insertion(nmax)
    return solve(nmax,h)
def coefficient(n,cut,b_power=None,color=None,log_power=None,*,top=-1):
    if b_power is not None and b_power<=-2:top=-2
    t=table(n,top=top)[cut]
    a=np.full((5+top,7,5,len(BASIS)),Q(0),dtype=object)
    for (b,c,k,j),p in t.items():a[b+4,COLORS.index(c),k,j]=p[n+1]
    return a[tuple(slice(None)if i is None else s.index(i)for i,s in
               zip((b_power,color,log_power),(POWERS[:5+top],COLORS,tuple(range(5)))))]
def evaluate(z,nmax=0,digits=40,*,top=-1):
    return {c:uv.evaluate(z,nmax,digits,rows=t)[:top+5].T for c,t in table(nmax,top=top).items()}
if __name__=='__main__':
    from v20rfseven_guard import install
    import sys
    install(930)
    if len(sys.argv)>1 and sys.argv[1]=='low':save_low(int(sys.argv[2])if len(sys.argv)>2 else 32)
    else:save(int(sys.argv[1])if len(sys.argv)>1 else 0)

