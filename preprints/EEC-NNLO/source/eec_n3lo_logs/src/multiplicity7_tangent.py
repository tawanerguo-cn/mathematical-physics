"""Directional necessary conditions at a prescribed f ray."""
from itertools import combinations
from functools import lru_cache
from math import gcd
from multiplicity7 import MASK,PAIRS,heights,faces,eliminate
import ring7


def differential(g,ray,dr):
    M,h=heights(g,ray)
    tree=len(g)==13
    b = g[6]
    groups = g[7+b:] if not tree else ()
    fixed = (g[1:11] if tree else g[1:6]+g[7:7+b])+bytes([127])
    der=[-999]*21
    def add(m,q,w):
        for j in MASK[m]:
            if h[j]==q:der[j]=max(der[j],w)
    for t,m in enumerate(fixed[:-1]):
        add(m,ray[t],dr[t])
    add(127,0,0)
    d=(ray[g[11]],) if tree else ray[5+b:13]
    dd=(dr[g[11]],) if tree else dr[5+b:13]
    delta=max(v for q,v in zip(d,dd) if q==M)
    for i,j in combinations(range(len(d)),2):
        add(sum(groups[i:j]),d[i]+d[j]-M,dd[i]+dd[j]-delta)
    assert min(der)>-999
    return h,delta,tuple(der)


@lru_cache(None)
def forest_data():
    import numpy as np
    root=[]
    W=[]
    def idx(i,j):return PAIRS.index(tuple(sorted((i,j))))
    for parent, end in ring7.forests(7):
        values=[0]*26
        for i,j in enumerate(parent,2):
            if i==j:continue
            values[idx(i,j)]+=1
            values[21+j-2]-=1
        root.append(values)
        direct=values.copy();direct[0]+=1
        W.append(direct)
        for j,r in enumerate(end,2):
            indirect=values.copy()
            indirect[idx(1,j)]+=1;indirect[idx(0,r)]+=1
            indirect[21+j-2]-=1
            W.append(indirect)
    return (np.asarray(root,dtype=np.int16),np.asarray(W,dtype=np.int16))


@lru_cache(40000)
def active(h,c):
    import numpy as np
    x=np.asarray([*h,*c],dtype=np.int32)
    groups=[]
    for mat in forest_data():
        v=mat@x
        groups.append(mat[v==v.max()])
    return groups


def disprove(items):
    # Store inequalities row . x <= bound.
    while items:
        if min(items.values())>=0:return False
        n=len(next(iter(items)))
        pos=[0]*n;neg=[0]*n
        for a in items:
            for i,v in enumerate(a):
                if v>0:pos[i]+=1
                if v<0:neg[i]+=1
        if not n:return True
        i=min(range(n),key=lambda j:pos[j]*neg[j])
        plus=[];minus=[];keep={}
        for row,b in items.items():
            c=row[i];w=row[:i]+row[i+1:]
            if c>0:plus.append((c,w,b))
            elif c<0:minus.append((-c,w,b))
            elif not any(w):
                if b<0:return True
            else:keep[w]=b
        for a,u,b in plus:
            for c,v,d in minus:
                k=tuple(a*t+c*r for t,r in zip(v,u))
                z=a*d+c*b
                if not any(k):
                    if z<0:return True
                    continue
                div=gcd(*k,z)
                if div>1:
                    k=tuple(t//div for t in k);z//=div
                if k not in keep or z<keep[k]:keep[k]=z
        items=keep
    return False


def cone(h,c,da,db,dU,dh):
    import numpy as np
    x={}
    A,B,Q,W=eliminate(h,c)
    assert max(map(abs,dh))<=12
    for j,a in enumerate(c):
        terms=[]
        if not a:terms.append(0)
        if h[j+1]-a==A:terms.append(da-dh[j+1])
        if h[j+6]-a==B:terms.append(db-dh[j+6])
        if terms:x[tuple(-int(i==j) for i in range(5))]=min(terms)
    if (A==0 and da<0) or (B==0 and db<0):return None
    for t,mat in enumerate(active(h,c)):
        val=mat[:,:21]@np.asarray(dh,dtype=np.int16)
        target=-(2-t)*(da+db)-dU
        for row,z in zip((mat[:,21:]+1).tolist(),val.tolist()):
            r=tuple(row);b=target-z
            if not any(r):
                if b<0:return None
            elif r not in x or b<x[r]:x[r]=b
    return x


@lru_cache(None)
def field():
    from common import flint_imports
    return flint_imports().fmpz_mat


def pivots(mat):
    u=field()(mat.T.tolist())
    r,den,n=u.rref()
    ids=[]
    t=0
    for j in range(n):
        while not r[j,t]:t+=1
        ids.append(t)
        t+=1
    return ids


@lru_cache(25000)
def reduced(h,c):
    import numpy as np
    x=np.asarray([*h,*c],dtype=np.int32)
    e=np.eye(26,dtype=np.int32)
    parts=[e[21:]]
    for j in (1,6):
        parts.append(np.vstack((e[j:j+5]-e[21:],e[0]*0)))
    parts.extend(active(h,c))
    keep=[];used=set();faces0=[]
    for b,mat in enumerate(parts):
        if b<3:
            q=mat@x
            mat=mat[q==(q.min() if b==0 else q.max())]
        faces0.append(mat[0].astype(np.int32))
        if len(mat)>1:
            keep.append(mat[1:]-mat[0])
        used.update(np.flatnonzero(mat[:,:21].any(axis=0)))
    if keep:
        mat=np.vstack(keep).astype(np.int32)
        if len(mat)>20:mat=mat[pivots(mat)]
    else:
        mat=np.zeros((0,26),dtype=np.int32)
    return mat,tuple(sorted(used)),np.asarray(faces0)


def rank_pair(g,ray):
    import numpy as np
    M,h=heights(g,ray)
    tree=len(g)==13
    b=g[6];ix=5+b
    groups=() if tree else g[7+b:]
    mat,use,forms=reduced(h,ray[13:])
    n=16 if tree else 19
    eye=np.eye(n,dtype=np.int32)
    basis=np.zeros((26,n),dtype=np.int32)
    basis[21:]=eye[-6:-1]
    peak=([g[11] if g[11]<10 else n-1] if tree else
          [j for j in range(ix,13) if ray[j]==M])
    up=eye[peak[0]]
    ties=[eye[v]-up for v in peak[1:]]
    active=set(use)
    seen=set()
    def term(m,v,row):
        for k in MASK[m]:
            if h[k]==v and k in active:
                if k in seen:ties.append(row-basis[k])
                else:basis[k]=row;seen.add(k)
    term(127,0,eye[-1])
    for j,m in enumerate(g[1:11] if tree else g[1:6]+g[7:7+b]):term(m,ray[j],eye[j])
    for i,j in combinations(range(len(groups)+1),2):
        term(sum(groups[i:j]),ray[ix+i]+ray[ix+j]-M,eye[ix+i]+eye[ix+j]-up)
    assert seen==active
    _,a,b,q,w=forms@basis
    delta=2*(a+b)+q+eye[-6:-1].sum(axis=0)+up-(g[0]-1)*(w-q-a-b)
    rows=(mat@basis).tolist()
    rows.extend(t.tolist()for t in ties)
    rows.append(eye[n-6+ray[13:].index(0)].tolist())
    r=field()(rows).rank()
    r1=field()(rows+[delta.tolist()]).rank()
    return n-r,r1-r

@lru_cache(120000)
def vertices(items):
    """Incremental double description in (t0,...,t4,scale)."""
    import numpy as np
    A=[(0,0,0,0,0,1)]+[tuple(-v for v in row)+(bound,)for row,bound in items]
    ids=pivots(np.asarray(A,dtype=np.int32))
    assert len(ids)==6,(A,ids)
    bb=field()([A[i]for i in ids])
    inv=bb.inv()
    det=abs(int(bb.det()))
    rays=[]
    for j in range(6):
        v=tuple(int(inv[i,j]*det)for i in range(6))
        g=gcd(*v)
        rays.append((tuple(t//g for t in v),63^(1<<j)))
    flag=64
    for i,a in enumerate(A):
        if i in ids:continue
        old=[];minus=[];plus=[]
        for v,k in rays:
            b=sum(u*w for u,w in zip(v,a))
            old.append((v,k,b))
            if b<0:minus.append((v,k,b))
            elif b>0:plus.append((v,k,b))
        if not minus:continue
        rays=[(v,k if b else k|flag)for v,k,b in old if b>=0]
        for v,k,b in plus:
            for w,j,d in minus:
                common=k&j
                if common.bit_count()<4:continue
                if sum(1 for _,h,_ in old if h&common==common)>2:continue
                y=tuple(b*q-d*r for r,q in zip(v,w))
                g=gcd(*y)
                rays.append((tuple(t//g for t in y),common|flag))
        flag*=2
        if not rays:break
    assert all(sum(x*b for x,b in zip(r,a))>=0 for r,k in rays for a in A)
    return tuple(y for y,k in rays if y[-1])


@lru_cache(100000)
def specific(h,c,da,db,dU,dh):
    import numpy as np
    x=cone(h,c,da,db,dU,dh)
    if x is None:return ()
    if disprove(x):return ()
    A,B,Q,W=eliminate(h,c)
    valid=[]
    for v in vertices(tuple(sorted(x.items()))):
        assert max(map(abs,v))<10000
        k=v[-1]
        if min(v[i] for i in range(5)if c[i]==0)!=0:continue
        if max(([0] if A==0 else [])+[k*dh[t+1]-v[t]for t in range(5)if h[t+1]-c[t]==A])!=k*da:continue
        if max(([0] if B==0 else [])+[k*dh[t+6]-v[t]for t in range(5)if h[t+6]-c[t]==B])!=k*db:continue
        z=np.asarray([*(q*k for q in dh),*v[:-1]],dtype=np.int32)
        if all((mat@z).max()+sum(v[:-1])==k*(-(2-b)*(da+db)-dU)
               for b,mat in enumerate(active(h,c))):
            valid.append(v)
    return tuple(valid)


def direct(g,i,j,sign):
    dr=tuple(sign*(b-a)for a,b in zip(i,j))
    h,dU,dh=differential(g,i,dr)
    a,b=faces(g,i)[2:4]
    u,v=faces(g,j)[2:4]
    for vec in specific(h,i[13:],sign*(u-a),sign*(v-b),dU,dh):
        yield tuple(t*vec[-1] for t in dr[:13])+vec[:5]

def vrank(g,i,dr):
    k=48*max(map(abs,dr))+1
    t=tuple(k*a+b for a,b in zip(i,dr))
    assert max(map(abs,t))<10000000
    u,r,a,b,q,w=faces(g,t)
    assert w-q-a-b==k and r==0 and sum(t[13:])+u+q+2*(a+b)==k*(g[0]-1)
    return rank_pair(g,t)
