"""Rest of the mirror transfer: isolated-leg derivative, scalar radial terms, and intersections."""
from v20rfseven_guard import install
if __name__=='__main__':install(855)
from v20backrrone_flip import *
import sympy as s

@cache
def isolate(z,m,x,y,v,p,a,c):
    G=at(outer(z,m,1,0),1)
    if not G:return ZERO
    R=ZERO
    for key,w in reduce(x,y,v,p,a,c).items():R+=w*high.inner(*key,False)[0]
    return jet(G*R)
@cache
def splitG(z,m,i,j,n,v,p):
    assert n==0
    A=mul(bubble(-i,-j,-1,-1),outer(z,m,0,-2))
    return jet(at(A,1)*high.beta(v,0,-v-p,0)/2)
def readflip(key):
    return json.loads((results/f'v20backrrone_flip{key}.json').read_text('utf8'))
def compute():
    L=readflip('small')
    T=readflip('data')
    W=[]
    for x,y in ((0,0),(1,0),(-1,0),(0,1)):
        zetas(x,y)
        for f in (isolate,splitG,double):f.cache_clear()
        V=defaultdict(lambda:P([]))
        for idx,typ,h,p in L:
            q=P(list(map(Q,p)))
            if typ==0:d=double(tuple(h))
            elif typ==1:d=isolate(*h)
            else:d=splitG(*h)
            V[idx]+=jet(q*d)
        W.append(V)
    R={str(i):{str(j-4):str(convert([U[i][j]for U in W]))for j in range(5)}for i in range(len(T['ids']))}
    (results/'v20backrrone_flipbase.json').write_text(json.dumps(R,indent=1)+'\n',encoding='utf8')
    return R

def join(pairs=((3,6),(3,5),(2,5))):
    T=readflip('data')
    R=readflip('base')
    need={i for i,*v in readflip('log')}
    log={} if pairs==((3,6),)else json.loads((results/'v20backgap01_flip.json').read_text('utf8'))
    out={p:{}for p in pairs}
    for i,(k,d,name,c)in enumerate(T['ids']):
        if (k,d)not in out:continue
        z=str(i)
        if i in need:assert z in log,z
        V=out[k,d].setdefault(name,{x:{str(j):'0'for j in range(-4,1)}for x in colors})
        for j in V[colors[c]]:
            V[colors[c]][j]=str(s.expand(s.sympify(R[z][j])+s.sympify(log.get(z,{}).get(j,'0'))))
    for (k,d),V in out.items():
        print(k,d,'families',len(V),flush=True)
        (results/f'v20backrrone_flip_{k}_{d}.json').write_text(json.dumps(V,indent=1)+'\n',encoding='utf8')
    return out

if __name__=='__main__':
    if '--join'in sys.argv:join()
    else:
        compute()
        join(((3,6),))
