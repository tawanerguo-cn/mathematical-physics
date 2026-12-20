"""Two descendants of the J=10 Euler identity. Keep the cubic multiplier."""
from v20jtri_insert import *
from v20jetF13_energy import lowers,triangles,denominator

def raw():
    rows=[]
    for c in range(3):
        t=lowers(c)
        a,d=triangles
        assert t[a]==t[d]
        for j,X,(p0,p1,p2,p3,z),w,idx in t[a]:
            assert p1==p3==-1 and 0<=X[1]+1<=2
            rows.append(((c,0),3,(10,),j,X,(p0,p2,z),w))
    return rows

def expand(tab,check=True):
    # u/(Q+u*S)^3 accompanies I=(13,13,15) and 1 accompanies
    # I=(13,15,15). Their sum shifts m by +1. Keep a decomposition.
    out=defaultdict(zero)
    for (((c,_),m,*u),*k),w in tab.items():
        def put(tag,l,sign):
            out[((c,tag),l,*u),*k]+=sign*w
        put(0,m+1,1)
        if check:
            put(1,m,1)
            put(2,m+1,1)
            put(2,m,-1)
    return clean(out)

def project_energy():
    data=raw()
    print('source',Counter(i for (i,_),*u in data),flush=True)
    tab=expand(angular(data))
    V,P,R,A=move_system(6)
    W=shifted_all(tab,6)
    x=reduce_v(W,V)
    print('v',len(x),flush=True)
    mid=compact_first(x,R)
    end=compact_last(mid,A)
    print('final',len(end),Counter((i,j)for (i,j),k,l in end),flush=True)
    assert all(v.prec>=8 and not v[0]for v in end.values())
    rows=[[idx,j,l,[str(v[k])for k in range(1,8)]]for (idx,j,l),v in sorted(end.items())]
    save(rows,'energy_rows')
    return rows

def compute(rows):
    V,P,R,A=move_system(6)
    Z=transport(A,boundary(V,P,R,A))
    vals=contract(Z,[(tuple(i),j,l,v)for i,j,l,v in rows])
    out={}
    for c in (0,1,2):
        total,single,double=[vals[c,i]for i in (0,1,2)]
        diff=[s.expand(x-y-z)for x,y,z in zip(total,single,double)]
        assert not any(diff)
        print('J10',c,total,flush=True)
        out[c]=dict(b={i-5:v for i,v in enumerate(total)},single=single,double=double,difference=diff)
    return out

if __name__=='__main__':
    import sys
    rows=project_energy() if '--reuse'not in sys.argv else json.loads((results/'v20jtri_energy_rows.json').read_text(encoding='utf8'))
    out=compute(rows)
    save(dict(scope='Only the two J=10 p=13 descendants of the energy identity. Includes (1+4b)(2+4b)(3+4b). Do not add separately to original groups.',
         powers=list(range(-5,2)),single_I=[13,15,15],double_I=[13,13,15],denominator=denominator.coeffs(),colors=out),'energy')
