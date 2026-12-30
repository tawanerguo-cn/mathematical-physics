"""Disjoint K3q;4 coefficients for the intersecting 012,023,0123 families.

All functions retain b=-epsilon through order b. The independent scalar master
is supplied by v20endFAstar. A missing b coefficient remains symbolic, which
is rejected by the complete assembly in v20jetjoin.
"""
import json
import sympy as sp
from functools import lru_cache
from v20endFAtable import read
from v20jet4 import results,colors
from v20endFAmain import previous
from v20endFASred import alpha as alpha_poly,read as srows
from v20endFAJ7red import common as j7_poly,read as jrows
from v20endFAang import groups
from v20endFAsplit import split60
from v20endFApoleang import records

b=sp.Symbol('b')
M1=sp.Symbol('EdgeM1')
powers=tuple(range(-7,2))
B=(1-b)*(1-2*b)*(1-3*b)

def vector(X):
    v=X['b']
    if isinstance(v,list):
        assert len(v)==len(X['powers'])
        v=dict(zip(X['powers'],v))
    return {int(i):sp.sympify(z)for i,z in v.items()}
def sumv(*vs):
    return {i:sp.expand(sum(v.get(i,0)for v in vs))for i in powers}
def scale(v,g):
    P=sp.series(g,b,0,9).removeO().expand()
    return {j:sp.expand(sum(P.coeff(b,j-k)*v.get(k,0)for k in powers if k<=j))for j in powers}
def poly(p):
    return sum(sp.Rational(str(q))*b**int(k[9])for k,q in p.terms())
def core(idx,c):return vector(read(f'v20endFAcore_{idx}_{c}.json'))
def angular(idx,t,c):return vector(read(f'v20endFApoleexact_{idx}_{t}_{c}.json'))

def edge():
    U=vector(read('v20edgeU.json'))
    V=read('v20edgeZ.json')
    Z=dict(zip(V['powers'],map(sp.sympify,V['exact'])))
    assert set(U)==set(Z)=={-2,-1,0}
    return sumv(U,Z)

def j7rest(c):
    tree=read('v20endFAJ7tree.json')
    safe=read('v20endFAJ7safe.json')
    mix=read('v20endFAJ7mix.json')
    assert set(map(int,tree))=={0,1,2,4,5,6,9,10,11}
    assert set(map(int,safe))==set(range(9))
    j=str(c)
    for v in tree.values():
        Y=v[j]
        assert Y['I']!=[7,15] or 4 not in Y['edges']
        assert not any(a['unregulated']for a in Y['audit'])
    A=sumv(*(vector(v[j])for v in tree.values()))
    H=sumv(*(vector(v[j])for v in safe.values()if j in v))
    Z=scale(edge(),-b*poly(j7_poly(c)))
    contact=vector(read('v20endFAJ7contact.json')[j])
    return sumv(A,H,contact,vector(mix[j]),core(761,c),Z)

@lru_cache(None)
def poles(c,t):
    if t==3 and c:return scale(poles(0,3),sp.Rational(-3 if c==1 else 1,2))
    V=scale(angular(763,t,c),1/(4+7*b))
    return sumv(V,*(angular(k,t,c)for k in previous(c,t)))

def normal(c):
    # Group 61 entries with a T pole were reduced using their full numerator.
    # Therefore 1061 must not be added. For 60,62,63 we must include every
    # term in which the pole was removed algebraically before the projection.
    return sumv(*(core(idx,c)for idx in (60,61,62,63,1060,1062,1063)))

def contacts(c):
    """Only the 60-63 rows. The native 7,13 graph belongs to a different sum."""
    block=read(f'v20endFAmixW_{c}.json')
    P=block['parts']
    z,e,j7,gram=(vector(P[k])for k in ('z','e','j7','gram'))
    ratio=(1,-sp.Rational(3,2),sp.Rational(1,2))[c]
    assert sumv(e,scale(vector(read('v20endFAmixW_0.json')['parts']['z']),ratio))==sumv()
    L=angular(781,1,c)
    logs=sumv(L,scale(angular(781,1,0),-ratio))
    w=sumv(z,e,scale(j7,1/(4+7*b)),scale(gram,1/B))
    assert sumv(w,vector(P['native']))==vector(block)
    return dict(r_face_log=logs,r_face_W=w)

def gram(c,master1=None):
    low=read('v20jetdbl_gram_low.json')[str(c)]
    high=read(f'v20endFAShigh_{c}.json')
    count=sum(len(V)for V in srows(c).values())
    assert count==low['records']+high['records']
    ref=vector(read('v20edgemaster.json'))
    if (results/'v20endFAstar.json').exists():
        full=vector(read('v20endFAstar.json'))
        assert all(not sp.expand(full[j]-v)for j,v in ref.items())
        ref=full
    if master1 is not None:ref[1]=sp.sympify(master1)
    ref.setdefault(1,M1)
    return sumv(scale(sumv(vector(low),vector(high)),1/B),scale(ref,poly(alpha_poly(c))/B))

def check(c):
    out={}
    for idx in (60,61,62,63):
        T=[row for row in groups()[idx][-1]if row[0]==c]
        n=len(T)
        regular=sum(min(d[1],d[4])>=0 for _,_,_,d,_,_ in T)
        assert regular==read(f'v20endFAcore_{idx}_{c}.json')['records']
        residue=sum(len(records(idx,c,orient))for orient in (0,1))
        lower=sum(map(len,split60(c)[0].values())) if idx==60 else 0
        assert regular+residue+lower==n
        out[idx]=dict(total=n,without_T=regular,with_T=residue,gram=lower)
    return out

def save(c,master1=None):
    counts=check(c)
    parts=dict(plain=normal(c),J7_lower=scale(j7rest(c),1/(4+7*b)),S_pole=gram(c,master1))
    for t in range(4):parts['pole_'+str(t)]=poles(c,t)
    parts.update(contacts(c))
    T=sumv(*parts.values())
    assert not T[-7] and not T[-6]
    assert all(not v.free_symbols for j,v in T.items()if j<=0)
    assert T[1].free_symbols<={M1}
    if M1 in T[1].free_symbols:
        assert T[1].coeff(M1)==(4,-1,0)[c]
    data=dict(scope='K3q;4 in groups 60 through 63 only',color=colors[c],
              counts=counts,records=sum(z['total']for z in counts.values()),
              master_b1_known=not T[1].free_symbols,b=T,
              epsilon={j:(-1)**(j%2)*z for j,z in T.items()},parts=parts)
    (results/f'v20endFAall_{c}.json').write_text(json.dumps(data,indent=1,default=str)+'\n',encoding='utf8')
    print(c,data['records'],T,flush=True)
    return data
if __name__=='__main__':
    import sys
    for c in map(int,sys.argv[1:]):save(c)
