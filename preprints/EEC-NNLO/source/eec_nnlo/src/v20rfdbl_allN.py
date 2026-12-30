"""Finite support, linear reductions and dimension-regulator certificates for all N >= 1.
Run from the eec_nnlo directory with src and build/lib in PYTHONPATH.
"""
from itertools import product,permutations
from v20rfdbl import GROUPS,save,load
from v20rfour import base_rows
from v20rfdbl_one import Shifted
from v20jetsch import fkey,pp,deg,split,flags,reduce1
from v20jetdbl_stage import factors
from v20rayaudit import audit
from v20fan import dd
import numpy as np

def raw_support():
    rows=[]
    for j,I,J,P in base_rows():
        if I not in GROUPS:continue
        assert (not set(J)-({7}if 15 in I else {7,11}))
        residual=[]
        for c,a,X,D,p,q in P:
            i1,i2,i3,i4,w=D
            assert min(D)>=-1 and w>=0
            pole=tuple(i for i,v in enumerate(D)if v<0)
            assert pole in ((),(1,),(2,),(3,),(1,2),(2,3))
            if len(pole)==2 and 15 in I:
                # Leaf exponent less the number of incident numerator edges.
                t=X[2]+1-i1-w
                u=X[3]+1-max(i2,i4)-w
                assert t>=0 and u>=(-1 if not J else 0)
                residual.append((t,u))
        rows.append(dict(j=j,I=I,J=J,count=len(P),two_mass_poles=len(residual),
                         min_leaf_orders=[min(v)for v in zip(*residual)]))
    return rows

def geometry(D,order):
    K=frozenset(k for k in D if len(k)>1)
    path=[]
    for i,j in enumerate(order):
        active=tuple(f for f in K if deg(f)[j])
        assert all(deg(f)[j]==1 for f in active)
        R=flags([split(f,j)for f in active],order[i+1:])
        signed=[str(pp(f))for f in K if any(v<0 for t,v in f)]
        if signed:
            assert order[-1]==10 and signed==['x - e'] and i>=len(order)-2
            if i+1==len(order):
                assert sorted(str(pp(f))for f in K)==['x + e','x - e']
        for row in R:
            for k,c in row:
                assert c==1 or (i+1==len(order)and c==-1 and signed)
        path.append(dict(axis=j,active=sorted(str(pp(f))for f in active),
                        signed=signed,flags=[sorted(str(c)for k,c in u)for u in R]))
        K=reduce1(K,j)
    assert not K
    return path

def forest():
    # Indices 0..4 = x,y,r,s,u, indices 8,9,10 = d,c,e, respectively.
    table=[]
    for a,p,j in product([7,11],[(1,2),(2,3)],[0,1]):
        J=(7,)*j
        R=Shifted((a,15),p,J)
        drop={fkey(R.z[2])}
        if j:drop.add(fkey(R.z[3]))
        assert all(not R.D[k].rank()for k in drop)
        D={k:v for k,v in R.D.items()if k not in drop}
        if a==7:order=(4,3,2,8,0,9)if 1 in p else(4,3,2,0,10,9)
        elif 1 in p:order=(3,4,2,8,0,9)if j else(4,2,9,1,0,8)
        else:order=(3,4,2,9,1,10)if j else(4,2,3,9,1,10)
        geom=geometry(D,order)
        fan=audit(D,{(0,)*len(D):1},list(order),False)
        zeros={tuple(v)for v,b,t in fan if not b}
        assert zeros=={tuple(int(i==k)for k in order)for i in (4,7+p[0],7+p[1])}
        table.append(dict(mask=a,poles=p,has_S7=j,order=order,
                          drop=sorted(str(pp(f))for f in drop),path=geom,
                          rays=sorted([v,b]for v,b,t in fan)))
    return table

def cauchy():
    geom=geometry([fkey(f)for f in factors()],(1,0,2,3))
    supports=[np.asarray([m[:4]for m,c in fkey(f)],dtype=np.int64)for f in factors()]
    parts=[u for u in supports if len(u)>1]
    eye=np.eye(len(parts),dtype=np.int64)
    M=np.vstack([np.c_[p,np.tile(eye[j],(len(p),1))]for j,p in enumerate(parts)])
    v=dd(M)[:,:4]
    v=v[v.any(axis=1)]
    slopes=np.asarray([np.min(v@q.T,axis=1)for q in supports]).T@np.array((1,2,0,-2,0,-2,1,1,1,0,-8,0))
    rays=sorted([r.tolist(),int(a),int(a+4*abs(r[1]))]for r,a in zip(v,slopes))
    assert len(rays)==12
    assert [r for r,a,b in rays if not a or not b]==[[0,0,-1,0],[0,0,1,0]]
    return dict(order=[1,0,2,3],path=geom,rays=rays)

def sectors():
    data=[]
    for perm in permutations(range(4)):
        def small(i,k):return int(perm.index(i)>k)
        def options(i,j):
            # G contributes the complete-beta branch only if detector i is
            # the smallest among the two detectors and leaf j.
            return [0,1]if perm.index(i)>max(perm.index(1-i),perm.index(j))else[0]
        for det in (0,1):
            for t,u in product(options(1,2),options(det,3)):
                slopes=[]
                for k in range(3):
                    x,y,r,s=[small(i,k)for i in range(4)]
                    def leg(i,m,g):
                        return 2*min(i,m)if g else x+y+m+min(x,y,m)-2*min(x,y)
                    slopes.append(2*(x+y)+leg(y,r,t)+leg((x,y)[det],s,u))
                assert min(slopes)>0
                data.append([perm,det,t,u,slopes])
    return data

def unshifted():
    # Keep the overall mass H^(-k-rho), also when k=0. Before any
    # angular integrations there is only one potentially resonant ray.
    from v20connection import initial
    rows=[]
    for masks in [(7,11,15),(7,15),(11,15)]:
        for p in [(),(1,),(2,),(3,),(1,2),(2,3)]:
            order=[1,2,3]+[4+i for i in range(len(masks)-1)]+[i+7 for i in p]
            D=initial(masks,p,(7,11))
            V=audit(D,{(0,)*len(D):1},order,False)
            flat={tuple(r)for r,z,m in V if not z}
            d=len(order)-3
            expected={(0,0,0)+tuple(int(i==j)for j in range(d))for i in range(d)}
            if len(masks)==3:expected.add((0,0,0)+(-1,)*d)
            assert flat==expected,(masks,p,flat)
            rows.append(dict(masks=masks,poles=p,axes=order,rays=sorted([r,z]for r,z,m in V)))
    return rows

def run():
    raw=raw_support()
    a=sectors();f=forest();d=cauchy()
    print('rows',len(raw),sum(v['count']for v in raw),'sectors with branch',len(a),
          'forest rays',[len(z['rays'])for z in f],'Cauchy',len(d['rays']))
    save(1,'allN_geometry',dict(raw=raw,unshifted=unshifted(),ind=a,one=f,dbl=d))

if __name__=='__main__':run()


