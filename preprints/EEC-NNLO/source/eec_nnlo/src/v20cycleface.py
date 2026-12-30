"""Regulator-independent face correction at V=0 in the four-cycle chart."""
from v20cycle import *
from v20rayaudit import audit
from v20last import euler
def face(S,A,shift='base'):
    x,y,r,s,u,v,t,a,d=ring().gens()[:9];H=1+t+a*(1+r)
    q=S.K.lookup[fkey(s)]
    I=eye(2);L=Mat([[0,0],[1,0]])
    src={}
    D={}
    for j,k in enumerate(S.K.keys):
        if j==q:continue
        P=pp(k).subs({'s':0})
        assert P
        add(D,P,I*int(S.D[k][0,0]))
        src[j]=P
    # exp(delta * log(y*lambda23/(lambda02 lambda13))) = (V*f)^delta
    expr=[(d,1),(1+t,2),(1+x,1),(1+a,1),(r,1),(x,-1),(H,-2)]
    if shift=='other':expr+=[(x,1),(a,1),(t,1),(1+a,-1),(1+t,-1),(d+1,1),(d,-1)]
    if shift is not None:
        for p,n in expr:add(D,p,L,n)
    K=Set(D);V={j:K.product([(P,1)])for j,P in src.items()}
    z=defaultdict(Rat)
    for k,g in A.items():
        if k[q]!=-1:continue
        w=K.one
        for j,i in enumerate(k):
            if j!=q and i:w=mul(w,power(V[j],i))
        z[w[1]]+=w[0]*g
    return D,{k:g for k,g in z.items()if g}
def evaluate_face(D,A,order=(2,6,4,0,7,8),N=9,show=False):
    Z=mzv(8)
    out={}
    for ind in range(2):
        Q0={k:Mat([[p[i]if j==ind else 0 for j in range(2)]for i in range(N+1)])for k,p in A.items()}
        Y=action(D,Q0,order,Z,N,show,join(Z.base,zero(1,Z.r)))
        out[ind]=normalise(Y,7)
    return out

jobs=[((13,15),(1,2,4),(13,)),((13,15,15),(1,2,4),()),((13,15),(0,3,4),(5,))]
def ordinary(k,col=4,show=True):
    S=Cycle(k[0],k[2])
    J,T=orient(k,col);idx=T[0][-1]
    E=S.expression(T)
    D,A=face(S,E)
    print('shape',len(E),len(A),flush=True)
    out=evaluate_face(D,A,show=show)
    assert not any(out[0].values()),out[0]
    raw=json.loads((results/f'v20cycle_{idx}_{col}.json').read_text(encoding='utf8'))
    r={i:sy.expand(v+sy.sympify(raw['b'].get(str(i),'0')))for i,v in out[1].items()}
    print('corrected',r,flush=True)
    V=dict(corrected={str(i):str(v)for i,v in r.items()},correction={str(i):str(v)for i,v in out[1].items()})
    (results/f'v20cycleface_{idx}_{col}.json').write_text(json.dumps(V,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    ctx.cap=14
    for k in jobs[:2]:ordinary(k)
