"""CDR trace reducer. Coefficients multiply -1/512, including spin trace 4."""
from v4g_tree import *
from flint import fmpq, fmpq_mpoly_ctx
from time import monotonic
import json,gzip
ctx=fmpq_mpoly_ctx.get(('s12','s13','s14','s23','s24','s34','L0','L1','L2','L3','L4'))
s=ctx.gens()
pairs=list(combinations(range(4),2))
def zero():return ctx.constant(0)
@lru_cache(None)
def dbl(x,y):
    return (sum(((x[i]*y[j]+x[j]*y[i])*p for (i,j),p in zip(pairs,s) if x[i]*y[j]+x[j]*y[i]),zero())
         +2*x[4]*y[4]*s[6]+sum(((x[4]*y[i]+x[i]*y[4])*s[7+i] for i in range(4)),zero()))
def replace(w,f,key,v):
    return tuple(v if t==key else t for t in w),tuple(tuple(v if t==key else t for t in line) for line in f)
def close(w,f,t,g):
    word=[E[0],*w,E[1],*reversed(t)]
    lines=list(f+g);power=0
    while True:
        i=next((i for i,ab in enumerate(lines) if any(type(x)==int for x in ab)),None)
        if i is None:break
        a,b=lines.pop(i)
        if type(a)!=int:a,b=b,a
        if a==b:power+=1;continue
        if a in word:word[word.index(a)]=b
        else:
            j=next(j for j,xy in enumerate(lines) if a in xy)
            x,y=lines.pop(j)
            lines.append((b,y if a==x else x))
    vec=[];names={}
    def token(x):
        if type(x)==int:return names.setdefault(x,12+len(names))
        vec.append(x);return len(vec)-1
    template=tuple(token(x) for x in word)
    assert len(vec)<=12 and len(vec)%2==0
    count=len(vec)//2+len(lines)
    return count,power,template,tuple(vec),tuple(lines)
@lru_cache(None)
def wick(template):
    words={(0,template):1}
    while True:
        out=Counter()
        for (power,w),c in words.items():
            idx=[k for k,a in enumerate(w) if a>=12]
            if not idx:
                out[power,w]+=c
                continue
            n=len(w)
            end,start=min(((j-i)%n,i) for i in idx for j in idx if i!=j and w[i]==w[j])
            t=w[start:]+w[:start]
            inside=t[1:end];tail=t[end+1:]
            k=len(inside)
            out[power+1,inside+tail]+=c*(-1)**k
            for h,v in enumerate(inside):
                out[power,(v,)+inside[:h]+inside[h+1:]+tail]+=2*(-1)**(k-h-1)*c
        if out==words:break
        words={k:c for k,c in out.items() if c}
    return tuple((n,w,c) for (n,w),c in words.items())
@lru_cache(maxsize=24000)
def pf(V):
    if not V:return ctx.constant(1)
    if len(V)==2:return dbl(*V)
    out=zero()
    for j,b in enumerate(V[1:],1):
        t=dbl(V[0],b)
        if t:
            if j%2:out+=t*pf(V[1:j]+V[j+1:])
            else:out-=t*pf(V[1:j]+V[j+1:])
    return out
@lru_cache(maxsize=2048)
def core(template,vec):
    out=defaultdict(zero)
    for p,t,c in wick(template):
        out[p]+=c*pf(tuple(vec[j] for j in t))
    return tuple((p,v) for p,v in out.items() if v)
def trace(w,f,t,g):
    out=defaultdict(zero)
    for p,(x,y) in enumerate(((None,None),(E[2],E[3]),(E[3],E[2]))):
        X,Y=replace(w,f,A,x) if p else (w,f)
        T,G=replace(t,g,A,y) if p else (t,g)
        count,n,W,V,lines=close(X,Y,T,G)
        d=4+int(p>0)-count
        c=(s[5] if not p else ctx.constant(-1))*fmpq(2**max(d,0),2**max(-d,0))
        for a,b in lines:c*=dbl(a,b)
        if c:
            for k,M in core(W,V):out[n+k]+=c*M
    return dict(out)
cols=('FFF','FFA','FAA')
def compute(diags):
    out=defaultdict(lambda:defaultdict(zero));now=monotonic()
    for i,(tag,a,c,w,f,e,l) in enumerate(diags):
        for b,h,t,g,d in born():
            T=trace(w,f,t,g)
            z=fmpq(c.numerator,c.denominator)*h
            co=zip(cols,color(a,b)) if tag in ('mixed','gluon') else [(a,2 if b==(2,3) else -2)]
            for label,v in co:
                if not v:continue
                r=out[(label,tuple(sorted(e+d+(12,))),l)]
                for p,M in T.items():r[p]+=M*(z*v)
        if (i+1)%100==0:
            print(i+1,len(out),round(monotonic()-now,3),core.cache_info(),flush=True)
    return out
def serialize(out,name):
    cols=Counter();total=0
    with open(ROOT/'results'/name,'wb') as raw, gzip.GzipFile(name.removesuffix('.tmp'),'wb',mtime=0,compresslevel=5,fileobj=raw) as file:
        file.write(b'{"multiplier":[-1,512],"rows":[')
        for (col,e,l),P in sorted(out.items()):
            t=[[int(c.p),int(c.q),p,*map(int,k)] for p,M in sorted(P.items()) for k,c in M.terms()]
            if t:
                if total:file.write(b',')
                file.write(json.dumps([col,e,l,t],separators=(',',':')).encode())
                cols[col]+=1;total+=len(t)
        file.write(b']}\n')
    print(name,sum(cols.values()),total,cols,flush=True)
