"""Cut 1, detector 01. Integrate d and c before the moving Y, X and h poles."""
from v20rvjet_euler import *
from v20jric_p import rows,gamma_key as g0
from v20rvjet_rat import gamma,reg,combine
from math import comb
from v20input import results
import json
def gamma_key():
    return combine(g0(),gamma(((1,1),(1,1)),((1,2),))[1])
def weights():
    for (i,k,w,e,u,m,y),v in rows(2).items():
        assert i==0 and y>=0 and m+y<=0
        # c is the hypergeometric parameter, so D=D1-c h U and L=(Y D+H^2 X)/U.
        # s=-c h U/D. Its upper limit is -h U/D0, and D=D1/(1-s).
        for q in range(y+1):
            K=m+q
            T0=v*comb(y,q)*2/b
            if K==0:
                T=[(0,j,T0/(-2*b))for j in (0,1)]
            else:
                T=[(l0,0,T0*comb(-K-1,l0)/(l0-2*b))for l0 in range(-K)]
            for l0,r,v0 in T:
                for slot in (0,1):
                    f=((X,y-q),(Y,k+q),(S,w-1),(a,e-slot),(U,u-y+l0),
                       (1+X,-1),(E,slot),(h,l0),(D0,-l0),(D1,K),(H,2*(y-q)))
                    yield tuple((p,t)for p,t in f if t),slot*2+r,v0
def chain2():
    G=chain(det2(),'Y')
    G.append(Push(G[-1].next,'X',[(X+1,None)]))
    return G+[Push(G[-1].next,'h',endpoint=0)]
def save(e,T):
    D=dict(dim=e.d,terms=[[[[str(P[i]),k]for i,k in p],l,list(map(str,v.coeffs()))]for (p,l),v in T.items()])
    (results/f'v20rvjet_d2c_{e.name}.json').write_text(json.dumps(D,separators=(',',':'))+'\n',encoding='utf8')
def load(e):
    D=json.loads((results/f'v20rvjet_d2c_{e.name}.json').read_text(encoding='utf-8'))
    assert D['dim']==e.d
    by={str(p):i for i,p in enumerate(P)}
    return {(tuple(sorted((by[i],k)for i,k in p)),l):Series([Q(x)for x in v],prec=NQ)for p,l,v in D['terms']}
def run():
    T=pack(weights(),2)
    print('initial',shape(T),flush=True)
    for e in chain2():
        op=Euler(e)
        T=op.run(T)
        print(e.name,shape(T),flush=True)
        save(e,T)
    return T
if __name__=='__main__':
    from v20rvjet_d2fast import run2,finish
    finish(*run2())

