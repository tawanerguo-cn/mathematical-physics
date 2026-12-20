"""Generalized unitarity of the CDR vector singlet box from Abelian open lines."""
from itertools import permutations,product
from v4test_cuts import (ROOT,eta,pol,matrices,slash,prop,adj,tr,sq,point,sample,
                         table,coverage,cut_tab,digest,json,np)

def qed(G,p,legs):
    """Abelian tree on one open quark line, arbitrary off-shell bosons."""
    def term(v):
        x,T=v[0]
        q=p+x
        for k,b in v[1:]:
            T=T@prop(G,q)@b
            q=q+k
        return T
    return sum(term(v) for v in permutations(legs))

def physical(p,A,k,l):
    """R = subset of {off-shell g(12), g3, g4}. The cut carries a quark pair."""
    i,j,a,b=p
    d=len(i)
    G=matrices(d)
    I,J,K,L=[slash(G,x) for x in (i,j,k,l)]
    H=(-sum(p),G[:,None])
    C=(i+j,G[None,:])
    W=-eta(d)[:,None]*eta(d)[None,:]
    out=0.
    assert A in (3,7,11,12,15)
    for e,f in product(pol(a),pol(b)):
        E,F=(a,slash(G,e)),(b,slash(G,f))
        B=qed(G,i,(H,E,F))
        ext=tr(I@C[1]@J@adj(G,B))
        legs={3:C,4:E,8:F}
        u=qed(G,k,[H]+[v for m,v in legs.items() if not A&m])
        v=qed(G,-l,[v for m,v in legs.items() if A&m])
        out+=np.sum(W*ext*tr(K@u@L@v)).real
    return out/(512*sq(i+j))

def run():
    rows=table('test_box')
    info=coverage(rows)
    info['sha256_decompressed']=digest('test_box')
    checks=[]
    for seed,d,A in product([21,133],[4,6,8],[3,7,11,12,15]):
        p=point(d,seed)
        k,l=sample(p,A,seed)
        num=cut_tab(rows,p,A,k,l)[-1]
        tree=(physical(p,A,k,l)+physical(p,A,l,k))/2
        err=abs(num-tree)/max(1,abs(tree))
        checks.append(dict(seed=seed,D=d,mask=A,table=num,tree=tree,error=err))
        assert err<1.e-9,checks[-1]
    info['tests']=checks
    info['max_error']=max(t['error'] for t in checks)
    print('vector singlet',len(checks),'cuts, max',info['max_error'])
    (ROOT/'results/v4test_box_cuts.json').write_text(json.dumps(info,indent=2)+'\n')

if __name__=='__main__':run()
