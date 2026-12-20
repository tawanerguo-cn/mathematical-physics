"""Join only those color projections in which the unresolved maximal cut cancels."""
from v20rvjet_assembly import *
from v20jpent_master import full0,together0
from v20rvjet_rat import R
from collections import defaultdict

def residual(det,weights):
    D=defaultdict(R)
    for c,w in zip(PRIMARY,weights):
        if w:
            for k,t in full0(det,c).items():D[k]+=w*t
    return {k:v for k,v in D.items()if v}
def outer():
    data=build(('v20jpent_answer',))
    missing=list(map(index,data['missing_families']))
    L=fetch('v20jpent_lower33')
    partial=list(map(index,L['partial_families']))
    assert len(missing)==len(partial)==33 and set(missing)==set(partial)
    V=data['subtotal_A3_RV_b']
    H={c:A3(r)for c,r in L['contracted_A3_RV_b'].items()}
    return {c:{p:s.expand(V[c][p]+H[c][p])for p in P} for c in PRIMARY}
def add_projection(T,weights,extra=None):
    Y={p:s.expand(sum(w*T[c][p]for c,w in zip(PRIMARY,weights))) for p in P}
    if extra is not None:Y={p:s.expand(v+extra[p])for p,v in Y.items()}
    assert all(not v.free_symbols for v in Y.values())
    return dict(weights=weights,A3_RV_b=Y,K3q3_epsilon=convert(Y))
def combinations():
    leading=(1,2,4)
    for j in range(3):assert not residual(j,leading)
    T=outer()
    out=dict(scope='Linear projections of the three primary colors in the order FFF, FFA, FAA. Lower terms for each color are incomplete until the residual maximal cut has been included.',
             before_maximal_cut_A3_RV_b=T,
             FFF_plus_2FFA_plus_4FAA=add_projection(T,leading))
    if (results/'v20jpent_rpole.json').exists():
        coeff=(1,0,-2)
        for j in (0,2):assert not together0(residual(j,coeff))
        out['FFF_minus_2FAA']=add_projection(T,coeff,A3(fetch('v20jpent_rpole')))
    return out
if __name__=='__main__':
    data=combinations()
    for c,U in data.items():
        if c.startswith('FFF'):print(c,U['K3q3_epsilon'])
    (results/'v20rvjet_linear.json').write_text(json.dumps(data,indent=2,default=str)+'\n',encoding='utf-8')

