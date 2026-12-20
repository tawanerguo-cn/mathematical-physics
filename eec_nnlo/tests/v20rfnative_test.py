"""Analytic and independent numerical checks on the W-free 012 x 023 term."""
import json
from collections import defaultdict,Counter
from math import prod
import sympy as sy
from v20rfnative import Q,b,one,series,cap,Rat,kernel,native,results
from v20rfnative_contact import polar,alpha
from v20rfnative_exact import contacts,groups
from v20jetmix import expand
from v20rfnative_res import exception

def data(name):
    return json.loads((results/name).read_text(encoding='utf8'))

def check_N0():
    # The two angular reductions may use different rational monomial bases.
    # Compare their coefficients of all independent angular columns.
    ds={tuple(d)for J,P in native(0)for c,j,x,d,v,q in P}
    def at(T,t,R,S):
        V=defaultdict(series)
        for (o,i,M),p in T.items():
            X=(t,1-t,R,1+R,t+R,1-t+R,S,1+S,S+(t if o else 1-t),1+R+S)
            V[o,i]+=p*prod(v**k for v,k in zip(X,M))
        return V
    for d in ds:
        old={(o,i,M[:-1]+(0,)):Rat(v.coeffs(),prec=cap)
             for (o,i,M),v in expand((),(-1,-2,0,-1),d).items()}
        for p in [(Q(3,7),Q(4,5),Q(5,3)),(Q(7,9),Q(1,7),Q(4,9))]:
            A=at(old,*p);B=at(kernel(d),*p)
            assert all(not (A[k]-B[k])for k in set(A)|set(B)),d
    C=contacts(0,'native')
    for c,T in C.items():
        if c in (0,1,2):
            ref=data(f'v20endFAmixW_{c}.json')['parts']['native']
            assert sum(T['powers'].values())==ref['records']
            assert all(not sy.expand(v-sy.sympify(ref['b'][str(k)]))for k,v in T['b'].items())
        else:assert not any(T['b'].values())
    print('N=0',len(ds),'angular columns and all W corrections through b^1 OK')

def check_linear(d):
    # An explicit O(r) rotation average, independent of shifted() and moment().
    a,l,e,m,k=d
    assert k==-1
    T=defaultdict(series);h=1+b
    j=l+m-1
    def term(q,n,u,p,s=0):
        N=a+e+j+n
        T[N,s,-1-N]+=q*alpha(N,p,j+u)
    term(e*(e+m+b)/h,-1,0,1)
    term(m*(e+m+b)/h,-1,-1,1)
    term(-1-(2*e+m)/h,0,0,2)
    term(2/h,1,0,3)
    term(-m/h,0,-1,2)
    term(-one,0,-1,1,-1)
    V=polar(a,l,e,m,1)
    assert all(not (T[x]-V.get(x,0))for x in set(T)|set(V)),d

def check_N1(tag):
    counts=Counter();pats=set();orders=Counter();special=Counter()
    for J,P in groups(1,tag):
        for c,j,x,d,v,q in P:
            counts[c]+=1
            pats.add(tuple(d))
            if d[4]>=0:continue
            h=sum(d)-x[2]-1
            if h<0:continue
            if exception(x,d):
                assert tag=='S';special[c]+=1;continue
            assert h<=1
            orders[c,h]+=1
            if h:check_linear(d)
    A=data(f'v20rfnative_1_{tag}.json')
    assert A['count']==sum(counts.values())
    assert set(map(int,A['values']))==set(counts)
    if tag=='native':
        assert len(pats)==120 and sum(counts.values())==79923
        assert sum(v for (c,h),v in orders.items()if h==1)==1410
    for c,n in counts.items():
        Q0=A['values'][str(c)]
        assert Q0['count']==n and Q0['resonant_rows']==special[c]
        assert all(Q0['contact_orders'].get(str(h),0)==orders[c,h]for h in (0,1))
        for j in map(str,range(-5,1)):
            val=lambda k:sy.sympify(Q0[k][j])
            assert not sy.expand(val('angular')-sum(sy.sympify(t['b'][j])for t in Q0['angular_by_J']))
            assert not sy.expand(val('b')-val('angular')-val('contact')-val('resonant_contact'))
            assert not val('b').free_symbols
            if tag=='S':
                ref=data('v20rfseven_residue.json')[str(c)][j]
                assert not sy.expand(val('rho_pole')+sy.sympify(ref))
            else:assert not val('rho_pole')
    print(tag,A['count'],dict(counts),'OK')

if __name__=='__main__':
    import sys
    tags=sys.argv[1:]or ['N0','native','direct','S','J']
    for tag in tags:
        if tag=='N0':check_N0()
        else:check_N1(tag)
    checks=data('v20rfnative_angles.json')
    assert len(checks)==6 and all(v['patterns']==120 and v['max_scaled']<1.e-9 for v in checks)

