"""Check the zero-slope support, counted partitions and final crossing sums."""
from collections import Counter
from v20endFAmixW import records
from v20endFAcollect import read,vector,sumv,powers,check,contacts,sp,colors,results
from v20endFAJ7red import read as jrows
from flint import fmpq as Q

def support(c,kind):
    W=Counter()
    for j,x,d,v,J in records(c,kind):
        if d[4]>=0 or x[2]-sum(d)+1+J.count(15):continue
        assert d[4]==-1 and d[1]+d[3]==1+J.count(15)
        W[j,tuple(x),d[0]+d[2],J]+=v
    return {k:q for k,q in W.items()if q}

def verify(c):
    col=colors[c]
    d=read(f'v20endFAall_{c}.json')
    assert d['color']==col
    assert d['records']==(6506,9224,12386)[c]
    assert d['counts']=={str(k):v for k,v in check(c).items()}
    for row in d['counts'].values():assert row['total']==row['gram']+row['without_T']+row['with_T']
    P=d['parts']
    T=vector(d)
    assert T==sumv(*(vector(dict(b=v))for v in P.values()))
    assert all(T[i]==sp.sympify(d['epsilon'][str(i)])*(-1)**(i%2)for i in powers)
    assert all(not t.free_symbols for t in T.values())
    for k,V in contacts(c).items():assert vector(dict(b=P[k]))==V
    assert not any(vector(read(f'v20endFApoleexact_780_1_{c}.json')).values())
    ratio=(Q(-1),Q(3,2),Q(-1,2))[c]
    assert support(c,'e')=={k:q*ratio for k,q in support(0,'z').items()}
    if c:
        from v20endFApoleang import raw
        from v20endFAJ7core import table
        table()
        for idx in (60,62,63,762):
            X=raw(idx,0,3)
            Y=raw(idx,c,3)
            assert X.keys()==Y.keys()and not any(X[t]*ratio+Y[t]for t in X)
    # Count every non-Z (7,15) or any (13,15) J7 tree exactly once.
    tree=read('v20endFAJ7tree.json')
    expect={k:len(t)for k,t in jrows(c).items()if len(k[0])==2 and 15 in k[0]
                       and not(k[0]==(7,15)and 4 in k[1])}
    actual={}
    for v in tree.values():
        g=v[str(c)]
        k=tuple(g['I']),tuple(g['edges']),tuple(g['J'])
        assert k not in actual
        actual[k]=g['count']
    assert actual==expect,(actual,expect)
    print(col,d['records'],'b^-4',T[-4],'b^-3',T[-3],flush=True)

def joined(c):
    col=colors[c]
    J=read('v20jetjoin_'+col+'.json')
    assert J['rg_ok']and not J['rows_left']
    V=vector(J)
    def part(k):return vector(dict(b=J['parts'][k]['b'],powers=J['powers']))
    def pad(v):return {j:v.get(j,0)for j in J['powers']}
    assert part('endFAall_'+str(c))==pad(vector(read(f'v20endFAall_{c}.json')))
    assert part('endFAmixW_native')==pad(vector(read(f'v20endFAmixW_{c}.json')['parts']['native']))
    assert V==pad(sumv(*(part(k)for k in J['parts'])))
    E=read('v20rvjet_audit.json')['K3q3_epsilon'][col]
    Z=read('v20endface_contact.json')['colors'][col]
    for j in range(-5,1):
        a=Z['remaining_K3_Laurent_targets']
        assert not sp.expand(V[j]*(-1)**(j%2)+sp.sympify(E.get(str(j),'0'))-sp.sympify(a.get(str(j),'0')))
    X=sp.expand(sp.sympify(E['1'])-V[1])
    assert X==sp.sympify(J['X'])
    assert not sp.expand(sp.sympify(Z['V0_before_X'])-X/48-sp.sympify(J['V0']))
    assert not sp.expand(sp.sympify(Z['J3q_before_X'])-X/3-sp.sympify(J['J3q']))
    print(col,'all rows, RG, V0 and J3q passed',flush=True)
if __name__=='__main__':
    import sys
    cmd=sys.argv[1:]
    for c in map(int,[a for a in cmd if a.isdigit()]or [0,1,2]):
        verify(c)
        if '--joined'in cmd:joined(c)
