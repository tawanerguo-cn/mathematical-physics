"""Hermite reduction over Q(k) at rational z, allowing coinciding roots."""
import time,json
from math import prod
from collections import defaultdict
from flint import fmpq_mat as Mat,fmpq_poly as Poly,fmpq as Q
from v20four_hermite import poly,parse
from v20sing_g import root,save,load

def reduce_k(d,z):
    def exact(p,q):
        a,r=divmod(p,q)
        assert not r
        return a
    factors={s:poly(parse(s).num,z)for s in d['powers']}
    assert all(factors.values())
    M=prod(p**d['powers'][s]for s,p in factors.items())
    L=M.gcd(M.derivative());D=exact(M,L)
    assert D.gcd(D.derivative()).is_constant()
    B=exact(D*L.derivative(),L)
    H={k:exact(D*f.derivative(),f) for k,f in factors.items()}
    X=Poly([0,1])
    def evaluate(arr):
        p=Poly()
        for (i,j,h,b),q in arr:
            assert not i and not b
            p[j]+=Q(q)*z**h
        return p
    weights=defaultdict(Poly)
    cache={}
    for i,p,q in d['weights'][0]:
        h=str(q)
        if h not in cache:cache[h]=exact(M,evaluate(q))
        weights[i]+=evaluate(p)*cache[h]
    h=D.degree();l=L.degree()
    m=max(h+l,max(p.degree() for p in weights.values()))
    basis=[j for j in range(m-h+2) if j!=l]
    cols=[(X**j).derivative()*D-B*X**j for j in basis]+[L*X**j for j in range(h)]
    A=Mat([[v[i]for v in cols]for i in range(m+1)])
    Y=A.inv()
    assert Y*A==Mat([[int(i==j)for j in range(m+1)]for i in range(m+1)])
    deg=[(len(t)if isinstance(t,list)else t)+2*y+len(v)+len(w) for t,y,v,w in d['states']]
    out=[]
    for level in range(max(deg),-1,-1):
        todo=[i for i,u in weights.items()if u and deg[i]==level]
        for j in range(0,len(todo),64):
            block=todo[j:j+64]
            w=Mat([[weights[i][p]for i in block]for p in range(m+1)])
            a=Y*w
            for col,i in enumerate(block):
                P=Poly()
                for r,v in enumerate(basis):P[v]=a[r,col]
                S=Poly([a[len(basis)+j,col]for j in range(h)])
                assert weights[i]==D*P.derivative()-B*P+L*S
                if P:
                    for v,k,c in d['matrix'][i]:
                        assert deg[v]==level-1
                        weights[v]-=P*c*H[k]
                out.append([i,list(map(str,P.coeffs())),list(map(str,S.coeffs()))])
    return dict(z=str(z),size=m+1,states=len(deg),coefficients=len(out),
                D=list(map(str,D.coeffs())),L=list(map(str,L.coeffs())),PS=out)
def run():
    checks=[]
    for z in (Q(1,2),Q(37,100)):
        for tag in ('g','cross_g'):
            t=time.perf_counter()
            h=reduce_k(load(tag),z)
            if z==Q(1,2):save(tag+'_hermite',h)
            info={k:v for k,v in h.items()if k!='PS'}
            info['name']=tag;info['seconds']=time.perf_counter()-t
            print(tag,z,info['size'],info['coefficients'],info['seconds'],flush=True)
            checks.append(info)
    (root/'results/v20sing_hermite.json').write_text(json.dumps(checks,indent=1)+'\n',encoding='utf-8')
if __name__=='__main__':run()
