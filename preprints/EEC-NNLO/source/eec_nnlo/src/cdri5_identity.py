"""Exact comparison against the four-dimensional exchange kernels in the pinned archive."""
from cdri5 import *
from idt5_scalar import terms,NAMES
import json,time
@lru_cache(None)
def mass(m):
    return sum((p for (i,j),p in zip(EDGES,G) if (m>>i)&(m>>j)&1),ZERO)
def diff():
    # Compare each of the five contractions before the orientation average.
    # K uses unit amplitude weight, AB weights are doubled to stay integral.
    direct=[defaultdict(lambda:ZERO) for _ in range(5)]
    for l,r in product(graphs(ORIENT[0],-3),graphs(X,-4)):
        p,s,w=l[3];q,t,h=r[3]
        weights=((p+s)*(q+t),s*(q+t-h),p*(q+t+h),(p+s-w)*t,(p+s+w)*q)
        if not any(weights):continue
        den=tuple(sorted(l[2]+r[2]))
        tr=sum((z*4**k for k,z in trace(l,r).items()),ZERO)
        for g,n in zip(direct,weights):
            if n:g[den]+=n*tr
    reductions.cache_clear();wick.cache_clear();pattern.cache_clear()
    for tag,ref in zip(NAMES,direct):
        for powers,c in terms(tag).items():
            den=[];num=R.constant(c)
            for sig,m in powers:
                k=sum(1<<(int(v)-1) for v in sig)
                if m<0:den.extend([k]*(-m))
                else:num*=mass(k)**m
            key=tuple(sorted(den))
            assert len(key)-num.total_degree()==2
            ref[key]-=(32 if tag=='AAAA' else 64)*num
    return tuple({k:v for k,v in x.items() if v} for x in direct)
def peel(d):
    out={}
    for j in range(6,-1,-1):
        for den in sorted(k for k in d if len(k)==j):
            v=d[den]
            for a in sorted(set(den),key=lambda a:len(mass(a))):
                z,v=divmod(v,mass(a))
                if z:
                    q=list(den);q.remove(a);q=tuple(q)
                    d[q]=d.get(q,ZERO)+z
            if v:out[den]=v
    return out

def certify(d,verbose=False):
    st=time.time()
    rows=[(0,len(d),sum(map(len,d.values())))]
    r=peel(d)
    u=Counter()
    for k in r:u|=Counter(k)
    if verbose:print('LCM',u)
    order=sorted(u,key=lambda k:len(mass(k)))
    for m in order:
        g=defaultdict(lambda:ZERO)
        for den,f in r.items():
            n=u[m]-den.count(m)
            if n:f=f*mass(m)**n
            h=tuple(v for v in den if v!=m)
            g[h]=g[h]+f
        r={k:v for k,v in g.items() if v}
        rows.append((m,len(r),sum(map(len,r.values()))))
        if verbose:print('factor',rows[-1],time.time()-st,flush=True)
    assert not r
    return dict(zero=True,LCM=u,progress=rows)
def run():
    res={}
    for k,d in zip(NAMES,diff()):
        res[k]=certify(d,True)
        (ROOT/'results/cdri5_identity.json').write_text(json.dumps(res,indent=1)+'\n')
if __name__=='__main__':run()
