"""Independent check of nominally scaleless 7 cuts using the angular Schwinger graph."""
from collections import defaultdict
from math import factorial
import json
from v20jthirteen_contact import data,labels,dest,results
from v20jthirteen import ctx,audit,audit0,evaluate
from v20tree import Set,exact,Rat,scaled
from v20jetsch import tensors,ang,gamma,Poly
from v20jseven_path import paths
from v20jseven_face import raytop
import sympy as sy


def uncut(I,p,raw):
    # Retain the gauge exponent, since the face solver can fix a different gauge.
    numer=defaultdict(Poly)
    for j,X,D,z,idx in raw:
        A=len(I)-sum(D)
        ex=list(X)+[0]*8
        ex[4]=len(I)-1
        z/=factorial(len(I)-1)
        for i,k in enumerate(D):
            l,r=ang[i]
            ex[l]-=k
            ex[r]-=k
            if k<0:
                ex[7+i]=-k-1
                z/=factorial(-k-1)
        ex[0]+=4-A
        ex[1]+=4-A
        c=Poly([0]*j+[z])*gamma(A)
        for f,l,R,w in tensors((15,)*len(I),p,D):
            row=w*c
            for m,r in R.terms():
                e=tuple(int(x)+int(y)for x,y in zip(ex,m))
                numer[e,f,l,2+X[3]-len(I)]+=row*r
    return {k:v for k,v in numer.items()if v}


def graph(key):
    i,I,p,J=key
    D={f:exact(t)for f,t in scaled(I,p,J).items()}
    order=tuple(j for j in range(5)if j!=1)+tuple(7+j for j in p)
    return D,order


def build(key,c):
    idx,I,p,J=key
    D,order=graph(key)
    B=Set(D)
    G=B.input(I,p,J,order,c,q=uncut(I,p,data()[key][c]),scale=True)
    E={k:Rat(v.coeffs())for k,v in G.items() if v}
    return D,E,order


def run():
    ctx.cap=15
    T=json.loads(dest.read_text(encoding='utf8'))
    left={(v['id'],tuple(v['edges']),v['color']):v for v in T['rows']}
    assert len(left)==len(T['rows'])
    count=groups=nrays=0
    comparisons=[]
    for key,G in data().items():
        D,order=graph(key)
        for c in G:
            D,E,order=build(key,c)
            count+=len(G[c])
            groups+=1
            if not E:continue
            V0=audit(D,E,list(order),False)
            nrays+=len(V0)
            bad=[(v,n,m)for v,n,m in V0 if not n and m<=0]
            if not bad:continue
            assert len(bad)==1 and bad[0][0][order.index(4)]==-1,(key,c,bad)
            H,F,V,h=raytop(D,E,tuple(sorted(order+(1,))),order,bad[0][0])
            if not F:continue
            ref=left.pop((key[0],key[2],c))
            last,o,cost=paths(H,V)[0]
            au=audit0(H,F,o)
            out=evaluate(H,{c:F},o,last)[c]
            for k in range(-len(o)-1,2):
                assert not sy.expand(out.get(k,0)-sy.sympify(ref['b'].get(str(k),'0'))),(key,c,k)
            comparisons.append(dict(id=key[0],p=key[2],color=c,raw_face=bad[0],order=order,
                                    terms=len(F),face_order=o,audit=au,exact=True))
            print('exact',key[0],key[2],labels[c],len(F),o,flush=True)
    assert not left,left
    assert (count,groups,len(comparisons))==(3579,165,28)
    out=dict(original_rows=count,groups=groups,rays=nrays,comparisons=comparisons,
             all_equal=True,source='v20jet4_rows.jsonl.gz',reference=dest.name)
    print('totals',count,groups,nrays,len(comparisons),flush=True)
    (results/'v20jthirteen_checkcontact.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':run()
