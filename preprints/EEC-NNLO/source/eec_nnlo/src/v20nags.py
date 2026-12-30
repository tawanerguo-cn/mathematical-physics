"""FAf, primary sphere at fixed secondary momentum K, real gluon g and spin N.
X=2P.K, Y=2P.g, H=2P.N, G=2g.N, P=q+qbar, N=Q-Qbar, t=2K.g.
The compact tree is already Born normalized (including the 1/32).
"""
from pathlib import Path
import gzip, json, time
from collections import defaultdict

from flint import fmpq_mpoly_ctx, fmpq
from v20ab_reduce import C,F,K,Primitive,pdata
import v20na_direct as na

root=Path(__file__).resolve().parents[1]
folder=root/'build'/'nags'
file=root/'results'/'v20nags_sphere.json.gz'
X,Y,s,t=map(F,C.gens())
D=1-X-Y-s-t
L=X*Y*t-D*t**2-s*Y**2
M=X**2-4*D*s
N=X*Y-2*D*t
R=t*X-2*s*Y
def sphere():
    lines={
      17:(1,(0,1,0),True), 18:(1,(Y,-1,0),True),
      13:(2,(s,0,1),False),14:(2,(s+X,0,-1),False),
      29:(3,(s+t,1,1),False),30:(3,(s+t+X+Y,-1,-1),False)}
    return Primitive(lines,(Y/2,X/2),(Y**2/4,N/4,M/4),None,None)

# Use a single common denominator (2L)^j, cancel at the end of each spin column.
def polys():
    ctx=fmpq_mpoly_ctx.get(('X','Y','s','t','u','A','H','G','c'))
    x,y,o,p,u,a,h,g,c=ctx.gens()
    d=1-x-y-o-p
    l=x*y*p-d*p**2-o*y**2
    m=x*x-4*o*d
    n=x*y-2*d*p
    r=p*x-2*o*y
    U=u-y/2; V=a-x/2
    W=m*U**2-2*n*U*V+y**2*V**2
    pm=h*l+(h*r-m*g)*U+(h*p*y+n*g)*V
    pv=(4*o*l-p**2*h**2+2*r*h*g-m*g**2)*(d*l-W)
    moments=[ctx.constant(1),pm,pm**2+pv,pm**3+3*pm*pv]
    args=(d,a,x-a,o,p,u,y-u,c,h-c,g)
    for den,row in na.load().items():
        # q and qbar exchange is exact after the full sphere average.
        dd=tuple(sorted({13:14,14:13,17:18,18:17,29:30,30:29}.get(k,k) for k in den))
        if den>dd:continue
        for b,v in enumerate(row):
            if not v:continue
            q=v.compose(*args)*(1 if den==dd else 2)
            z=int(q.degrees()[-1])
            parts=[{} for _ in range(z+1)]
            for indices,k in q.terms():
                e=list(indices);j=int(e[-1]);e[-1]=0
                parts[j][tuple(e)]=k
            out=sum(ctx.from_dict(part)*moments[j]*(2*l)**(z-j) for j,part in enumerate(parts) if part)
            coef=defaultdict(dict)
            for (i,j,k,l_,w,v,h,g,_),c0 in out.terms():
                coef[tuple(map(int,(w,v,h,g)))][(i,j,k,l_)]=c0
            yield den,b,z,{k:C.from_dict(v) for k,v in coef.items()}

def canon(name):
    return {'S14':'S13','S30':'S29',
            'L1814':'L1713','L1813':'L1714',
            'L1830':'L1729','L1829':'L1730',
            **{f'J14{i}{k}{j}':f'J13{i}{59-k}{j}' for i in [1,2] for j in [1,2] for k in [29,30]}}.get(name,name)
def combine():
    import psutil
    start=time.time()
    P=psutil.Process()
    sp=sphere()
    raw=defaultdict(dict)
    for den,b,z,terms in polys():
        d=tuple(k for k in den if k not in (12,28))
        # Put every term over s^2 (s+t)^2 (2L)^3 for light polynomial accumulation.
        f=(s**(2-den.count(12))*(s+t)**(2-den.count(28))*(2*L)**(3-z)).n
        for (w,v,h,g),u in terms.items():
            y=sp.get(d,w,v)
            if not isinstance(y,K):y=K({'const':y})
            p=u*f
            for name,k in y.d.items():
                if not isinstance(k,F):k=F.make(k)
                if not k.n:continue
                dest=raw[b,h,g,canon(name)]
                key=tuple(k.d.terms())
                dest[key]=dest.get(key,0)+p*k.n
        print(den,b,z,len(terms),len(sp.memo),round(time.time()-start,2),P.memory_info().rss//10**6,flush=True)
    out={}
    f=s**2*(s+t)**2*(2*L)**3
    for key,g in sorted(raw.items()):
        y=sum((F(n,C.from_dict(dict(d))) for d,n in g.items() if n),F())/f
        if not y.n:continue
        out[key]=y
        print(key,len(y.n),len(y.d),str(y.d.factor()),round(time.time()-start,2),P.memory_info().rss//10**6,flush=True)
    return out

def save(path,out):
    data=[[k,pdata(v.n),pdata(v.d)]for k,v in sorted(out.items())]
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_bytes(gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0))
def load(path=file):
    def pol(data):return C.from_dict({tuple(row[:-2]):fmpq(*row[-2:])for row in data})
    return {tuple(k):F(pol(n),pol(d)) for k,n,d in json.loads(gzip.decompress(path.read_bytes()))}
if __name__=='__main__':
    save(file,combine())

