"""Assemble the known pieces and specify the missing projected-triangle interface."""
from v20rfseven_guard import install
if __name__=='__main__':install(865)
from v20backm1rv_sum import *
def build():
    W=tab('m1rv_catani1')
    S=tab('r1s');Z=tab('neg_full','rows');D=tab('neg_full','derivative')
    T=tab('r1single');B=tab('xbub_2');X=tab('r1t_box')
    E=tab('m1rv_sum','neg')
    H=defaultdict(lambda:s.S.Zero,{tuple(k):s.sympify(v)for *k,v in json.loads((results/'v20vchi_hardXY.json').read_text(encoding='utf8'))['plus_t']})
    A={};R={}
    for c in range(7):
        for p in range(-5,1):
            z=lambda j:T[c,p,j]+B[c,p,j]+X[c,p,j]
            for j in (-3,-2,-1):
                if j==-1 and p>=-1:continue
                v=-j*Z[c,-j,p] if j<-1 else E[c,p,-1]+D[c,p]
                R[c,p,j]=s.expand(v-z(j))
            if p==-1:
                A[c,p]=s.expand(W[c,p,0]+W[c,p,1]+sum(H[c,p,j]for j in (-1,-2,-3))+
                       S[c,p]/3+Z[c,2,p]/4+Z[c,3,p]/8+(z(-1)-D[c,p])/2)
    assert not s.expand(A[5,-1]-tab('m1rv_Fff')[5,-1])
    assert all(not w for (c,p,j),w in R.items()if c==5)
    out=dict(scope='Conditional on mixed-ray cancellation. b^-1 physical m=1 coefficient = partial + 1/2 times [b^-1 q^-1] of direct and pinched triangles including boundary bubbles. q=chi+1. Required rows are cross checks, not evaluations of the missing integrals.',
             partial=pack(A),required=pack(R))
    (results/'v20backm1rv_checkpoint.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
    print('partial rows',len(A),'checks',len(R))
if __name__=='__main__':build()
