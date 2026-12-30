"""Check the source response in sections 60 and 60b with exact rational arithmetic."""
import argparse
from math import factorial
from itertools import product,permutations
from pathlib import Path
from random import Random
from collections import Counter

from harmonic_test import GRAPHS,Graph,Q,Mat,part,diag,boundary_values
from common import digest,save_result,RESULTS

EXTRA = {
    "two_loops": (4,[(0,4),(1,5),(2,6),(3,7),(4,5),(5,6),(6,7),(7,4),(4,6)]),
    "parallel": (3,[(0,3),(1,4),(2,5),(3,6),(6,4),(6,4),(5,6)]),
    "serial": (3,[(0,3),(1,4),(2,5),(3,6),(4,7),(7,6),(5,6)]),
}


def identities(graph,ell,eta):
    """Return responses to a full basis of arbitrary column sources."""
    B,P,C=graph.blocks([1/l for l in ell])
    D=B.inv()
    u=boundary_values(P,eta)
    if 0 in u:return None
    g=[u[i]*u[j]/l for (i,j),l in zip(graph.edges,ell)]
    Bg,Pg,Cg=graph.blocks(g)
    Dg=Bg.inv()
    ui=diag([u[i] for i in graph.I])
    et=diag(eta)
    assert Dg==ui.inv()*D*ui.inv()
    assert Pg==ui.inv()*P*et
    assert all(Cg[i,j]==C[i,j]*u[i]*u[j]for i in graph.T for j in graph.T if i!=j)
    # Direct signed Gaussian source formula.
    I,T,E=graph.I,graph.T,graph.E
    JI=part(graph.D,I,E)
    JT=part(graph.D,T,E)
    G=diag(g)
    analytic=G-G*JI.transpose()*Dg*JI*G
    leaf=analytic*JT.transpose()*et.inv()
    fixed=G*JI.transpose()*Dg*ui
    # Independently build the polynomial expression with no inverse potential.
    K=Mat(len(E),len(I))
    Y=Mat(len(E),len(T))
    def response(i,a):
        return P[i-len(T),a]if i in I else int(i==a)
    for k,(i,j) in enumerate(graph.edges):
        if i in I:K[k,i-len(T)]=u[j]/ell[k]
        if j in I:K[k,j-len(T)]=-u[i]/ell[k]
        for a in T:Y[k,a]=(u[j]*response(i,a)-u[i]*response(j,a))/ell[k]
    assert analytic==G-K*D*K.transpose()
    assert fixed==K*D and leaf==Y
    assert JI*analytic==Mat(len(I),len(E)) and JI*leaf==Mat(len(I),len(T))
    assert JI*fixed==ui
    # Simultaneous inversion of all boundary values leaves propagation
    # invariant and reverses the linear responses.
    assert analytic.transpose()==analytic
    assert (-K)*D*(-K).transpose()==K*D*K.transpose()
    assert (Pg*et.inv())==ui.inv()*P
    return [str(z)for matrix in (analytic,leaf,fixed)for z in matrix.entries()]


def domains(maximum=8):
    record={}
    for m in range(1,maximum+1):
        hist=Counter()
        for t in permutations(range(m)):
            split=[j for j in range(m+1) if
                all(t[l]<t[l+1]for l in range(j-1)) and
                all(t[l]>t[l+1]for l in range(j,m-1))]
            assert sum((-1)**(m-j)for j in split)==0
            assert split in ([],[t.index(m-1),t.index(m-1)+1])
            hist[len(split)]+=1
        assert hist[2]==2**(m-1) and sum(hist.values())==factorial(m)
        record[str(m)]=dict(total=sum(hist.values()),two=hist[2],empty=hist[0])
    return record


def compute():
    rng=Random(600026)
    out={}
    for name,(t,edges)in {**GRAPHS,**EXTRA}.items():
        if t<3:continue
        graph=Graph(t,edges)
        records=[]
        for s in product([-1,1],repeat=t):
            for turn in range(30):
                ell=[Q(rng.randint(1,17),rng.randint(1,13))for _ in edges]
                row=identities(graph,ell,list(map(Q,s)))
                if row is not None:break
            assert row is not None
            pos=[Q(rng.randint(1,11),rng.randint(1,13))for _ in range(t)]
            records.append([row,identities(graph,ell,pos)])
        out[name]=dict(edges=len(edges),terminals=t,loops=len(edges)-graph.n+1,
                       matrices=2*len(records),sha256=digest(records))
    order=domains()
    return dict(responses=out,total=sum(q["matrices"]for q in out.values()),
                orders=order,total_orders=sum(q['total']for q in order.values()))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=RESULTS)
    v=compute()
    save_result("source_checks.json",v,ap.parse_args().out)
    print(v["total"],v["total_orders"],digest(v))
