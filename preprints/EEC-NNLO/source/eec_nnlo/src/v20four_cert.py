"""Integer support certificate for all four-body rational numerators.

Only the common angular measure, without the harmless nonnegative
Jacobian from the subdivision of the energy ratio, is needed here.
All physical species orderings are included. This does not use a grid.
"""
from itertools import combinations,permutations,product
from collections import Counter
from pathlib import Path
from v11col import read,ring,add,clear,s
from v4b_codegen import regular
from v9cone_b import rational
import numpy as np
import json

root=Path(__file__).resolve().parents[1]
edges=list(combinations(range(4),2))
masks=[(1<<i)|(1<<j) for i,j in edges]+[7,11,13,14]
def support():
    tab=read()
    a,b,c,d,e,f=s
    v=ring();add(v,tab['M']);add(v,tab['N'],-1)
    p,den=clear(v)
    assert Counter(den)==Counter([5,5,6,6,9,9,10,10,12,13,13,14,14])
    delta,rem=divmod(p,b*c*d*e)
    assert not rem
    def powers(polys,den):
        rows=set(tuple(int(h) for h in m[:6])for p in polys for m,w in p.terms())
        return np.array([m+(0,)*4 for m in sorted(rows)])-np.array([den.count(i)for i in masks])
    U=[13,13,14,14]
    W=[5,6,9,10]+U
    F,A=regular()
    return {'F':powers(F,W),'A':powers(A,W+[12]),'M-N':powers([delta],W+[12]),
            'D':powers(rational(3),U+[12]),'E':powers(rational(4),[6,12,7,13,14,14]),
            'S':powers([clear(tab['S'])[0]], [3,12,7,11,13,14]),
            'spin':powers([s[0]**0],U+[12,12])}

def powers4(theta,rev,outer,chart):
    # H=1-m, u,v,p. Outer X cancels with dlog X -> dX independently.
    H,u,v,p=np.eye(4,dtype=int)
    X=u if not outer else 0*u
    Y=v
    if chart==0:r=2*X+2*Y+p
    elif chart==1:r=2*X+2*p;Y=v+p
    elif outer:r=2*p;Y=v+p
    else:r=2*p;X=u+p
    i,j=(1-theta)*(1-rev),(1-theta)*rev
    w=5*H+2*r+4*X+2*Y
    e=np.array([2*H+r,H+2*X+2*i*Y,H,H+r+2*X+2*j*Y,H+r,2*X+2*theta*Y])
    spin=[4*H+2*r+4*X+2*k*Y for k in (theta,i,j,j,i,theta)]
    for m in masks[6:]:
        q=np.array([h for h,d in zip(e,masks)if (m&d)==d])
        # H=0 forces (t/t0)=1. All positive factors in the m monomial
        # must be one on that face and are bounded away from zero nearby.
        for keep in [np.array([False,True,True,True]),e[5]==0]:
            assert (q[:,keep]==q.min(0)[keep]).all(1).any(),(m,theta,rev,outer,chart,q)
    return w,e,spin

def certificate():
    support4=support()
    rows={k:0 for k in support4};counts={k:[100]*4 for k in rows}
    residual={}
    for (theta,outer),rev,chart in product(((0,0),(1,0),(1,1)),range(2),range(3)):
        if outer and chart==1:continue
        w,e,spin=powers4(theta,rev,outer,chart)
        for pi in permutations(range(4)):
            order=[edges.index(tuple(sorted((pi[i],pi[j])))) for i,j in edges]
            z=e[order]
            masses=np.array([np.min([k for k,t in zip(z,masks)if (t&m)==t],0)for m in masks])
            for k,a in support4.items():
                val=(a@masses+w+(spin[order[0]] if k=='spin' else 0))
                mins=val.min(0)
                counts[k]=np.minimum(counts[k],mins).tolist()
                rows[k]+=val.shape[0]
                assert mins[0]>=1 and min(mins)>=0,(theta,rev,outer,chart,k,pi,mins)
                if k in ('S','E'):
                    for axis in ([1,2] if chart==2 and not outer else [2] if chart>0 else []):
                        if mins[axis]==0:residual[str((k,axis))]=residual.get(str((k,axis)),0)+1
    return dict(rows=rows,axes=['1-m','u','v','p'],minima=counts,
                integrable_using_collinear_zero=residual)

def moment_certificate():
    supp=support()
    records=[]
    mins={k:10 for k in supp}
    checked=0
    for small in range(3):
        for chart in range(-int(small==0),5):
            a,b,c,d=np.eye(4,dtype=int)
            if chart==-1:b+=d
            if chart==0:a+=d;c+=d
            if chart==1:d+=c;a+=d
            if chart==2:d+=a;c+=d
            if chart==3:a+=c;d+=a
            if chart==4:c+=a;d+=c
            if small==0 and chart>=0:d+=b
            assert abs(round(np.linalg.det([a,b,c,d])))==1
            L=np.array([0*a,a,a+b,a+b+c])
            classes=np.array([0,1,2,2,1,0])
            e=np.array([L[i]+L[j]+(k==small)*d for (i,j),k in zip(edges,classes)])
            def minimum(rows):
                m=rows.min(0)
                assert np.any((rows==m).all(1)),(small,chart,rows)
                return m
            scale=minimum(e)
            e-=scale
            for i in range(4):
                minimum(e[[j for j,pair in enumerate(edges) if i in pair]])
                minimum(e[[j for j,pair in enumerate(edges) if i not in pair]])
            m=2*(L.sum(0)+d)-4*scale
            assert min(m)>0 and max((e+m).max(0))<=12
            idx=[i for i in range(4) if (sum(e[:,i]==0)==5 or
                 (sum(e[:,i]==0)==3 and len({k for u,p in enumerate(edges) if not e[u,i] for k in p})==3))]
            assert len(idx)<=2
            records.append(dict(small=small,chart=chart,axes=idx,rates=m.tolist()))
            for pi in permutations(range(4)):
                ords=[edges.index(tuple(sorted((pi[i],pi[j])))) for i,j in edges]
                z=e[ords]
                masses=np.array([np.min([k for k,t in zip(z,masks)if (t&mask)==t],0) for mask in masks])
                # If the quark and gluon pairs both have scale q, the
                # determinant difference is proportional to q(q-2cos).
                spin=2*(L.sum(0)-2*scale+(classes[ords[0]]==small)*d)
                for key,v in supp.items():
                    val=v@masses+m+(spin if key=='spin' else 0)
                    assert val.min()>=0,(small,chart,pi,key,val.min(0))
                    mins[key]=min(int(val.min()),mins[key])
                    checked+=len(v)
    return dict(records=records,rows=checked,minima=mins)
if __name__=='__main__':
    out=certificate()
    print(out)
    out['moment']=moment_certificate()
    print(out['moment'])
    (root/'results/v20four_cert.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf-8')
