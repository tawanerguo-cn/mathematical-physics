"""Convert end weights to x,L and evaluate the common Euler transforms."""
from v20recoil367_seed import *
from v20recoil367_raw import root
from v20rb9_fast import outer_fast
from flint import fmpq as Q,acb_poly as AP
from collections import defaultdict
from math import comb
import json,gzip,time,sys
labels=((0,0),(-1,1),(0,1),(1,1))
@lru_cache(None)
def weights(m,n):
    W,G,A,S,D,odd=transform(m)
    path=root/f'build/v20recoil367/red{m}_{n}.json.gz'
    if not path.exists():path=root/f'results/v20recoil367_red{m}_{n}.json.gz'
    with gzip.open(path,'rt',encoding='utf8')as f:rows=json.load(f)
    R=defaultdict(lambda:defaultdict(Q))
    lm=min(min(dict(p).get('d - 1',0),dict(p).get('d + 1',0))for p,k,v in rows)
    for p,k,v in rows:
        L=dict(p);power=L.pop('d',0);tag=L.pop('h',0)
        i=L.pop('d - 1',0)-lm;j=L.pop('d + 1',0)-lm
        assert not L
        for q,z in enumerate(W.tolist()[k]):
            if not z:continue
            for u in range(i+1):
                for v0 in range(j+1):
                    coeff=z*comb(i,u)*comb(j,v0)*(-1)**(i-u)
                    key=power+u+v0+int(q in odd),tag,q
                    for h,g in enumerate(v):
                        if g!='0':R[key][h]+=Q(g)*coeff
    assert all(not any(V.values())for (a0,u,q),V in R.items()if a0%2)
    R={k:v for k,v in R.items()if any(v.values())}
    off=min(k[0]for k in R)//2
    T=defaultdict(lambda:defaultdict(Q))
    for (a0,u,q),V in R.items():
        p=a0//2
        # d^(2p) (d^2-1)^lm = (-1)^(p+lm) x^p L^(-p-lm)
        for j in range(p-off+1):
            sgn=-1 if (j+p+lm)%2 else 1
            for h,g in V.items():T[j-p-lm-2,u,q][h]+=g*comb(p-off,j)*sgn
    return off,{k:tuple(v.get(i,Q(0))for i in range(max(v)+1))for k,v in T.items()if any(v.values())}
def angular(m,b,n,N):
    off,T=weights(m,n)
    base=basis(m,b,N)
    h=1+b
    den=b**3*B(h,h)*(2*h-1)*(2*h)
    D=defaultdict(dict)
    for (j,u,q),v in T.items():
        a,s=labels[u]
        D[j,0,a,s,0][(367,'FFF'),q]=AP(list(v))(b)/den
    return base,D,off
def transfer(h,n,N,angles=('0.5',),shift=None,debug=False):
    ctx.prec=780 if N<219 else 950
    b=(h-1).mid();h=1+b
    if n==1:assert float(abs(b-C('0.043')))<1e-25
    start=time.time()
    out=defaultdict(lambda:C(0))
    for m in range(4):
        base,D,off=angular(m,b,n,N)
        if debug:print('stage',m,off,len(D),time.time()-start,flush=True)
        v=outer_fast(base,D,off,h,N,angles,shift or '1e-25',reg='1e-19'if N<219 else '1e-24')
        for j,z in v[(367,'FFF')].items():out[j]+=z
        if debug:print('block',m,[(j,z.str(14))for j,z in v[(367,'FFF')].items()],time.time()-start,flush=True)
    return {(367,c):{j:z*v for j,z in out.items()}for c,v in zip(('FFF','FFA','FAA'),(1,Q(-3,2),Q(1,2)))}
if __name__=='__main__':
    ctx.prec=760
    h=C('1.043')
    for t in sys.argv[1:]:
        m=int(t);w=angular(m,h-1,1,145)
        print('made',m,w[2],len(w[1]),flush=True)
        v=outer_fast(*w,h,145,('0.5','M1'),'1e-12',reg='1e-18')
        print(m,[(u,z.str(14))for u,z in v[367,'FFF'].items()],flush=True)
