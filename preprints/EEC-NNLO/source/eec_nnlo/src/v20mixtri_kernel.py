"""Pure-gluon labelled qgg triple-collinear coefficient from the original RRg trace."""
from collections import defaultdict
from itertools import permutations
from functools import lru_cache
import json
import v9factor as t

def projected():
    raw=defaultdict(lambda:t.C.constant(0))
    for col,w,E,p in t.rrblocks('RRg'):
        if col in ('FFF','FFA') and w[0]:
            raw[col,tuple(sorted(E))]+=p*w[0]/2
    # Original q, qbar, g,g,g. Average over the pair labels and sum which g stays hard.
    out=defaultdict(lambda:t.C.constant(0))
    for P in permutations((1,2,4)):
        q=(0,3)+P
        maps=[t.C.gen(t.edge(q[i],q[j]))for i,j in t.edges]
        masks=[sum(1<<q[i]for i in range(5)if m>>i&1)for m in range(32)]
        for (col,E),p in raw.items():
            e=tuple(sorted(masks[m]for m in E))
            if sum(m<=7 for m in e)>=2:out[col,0,e]+=p.compose(*maps)
    return {k:v for k,v in out.items()if v}

def derive():
    table=t.extract(projected())
    ans={}
    for col in ('FFF','FFA'):
        p,d=t.clear(t.factor(table[col]))
        g=p.gcd(d);p/=g;d/=g
        h=2*t.H*(t.H+t.J+t.K)+t.J**2+t.K**2
        N=p*t.J*t.K;D=d*h
        g=N.gcd(D);N/=g;D/=g
        assert all(not any(ex[:2]+ex[7:])for F in (N,D)for ex,w in F.terms())
        print(col,len(N),len(D),[(str(f),int(k))for f,k in D.factor()[1]],flush=True)
        V=t.T.gens()
        args=list(V);args[2]=t.b;args[3]=t.a;args[6]=t.z
        assert N.compose(*args)*D==N*D.compose(*args)
        ans[col]=(N,D)
    N,D=ans['FFF']
    from v9factor import x,y,z,a,b,c
    num=x*(1+x*x)+a*(x*(x+y)+(1-y)**3)+b*(x*(x+z)+(1-z)**3)-y*z*(a*a+b*b)
    U=list(V);U[4]=1-a-b
    assert N.compose(*U)*2*a*b*y*z==D.compose(*U)*num
    return ans['FFA']
file=t.root/'results/v20mixtri_kernel.json'
@lru_cache(None)
def kernel():
    if not file.exists():build()
    return tuple(t.read(v)for v in json.loads(file.read_text(encoding='utf8')))
def build():
    N,D=derive()
    v=list(map(str,(N,D)))
    file.write_text(json.dumps(v,indent=2)+'\n',encoding='utf8')
    return N,D
if __name__=='__main__':build()
