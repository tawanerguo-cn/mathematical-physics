"""The p=(0,2) terms with and without an extra moving energy denominator."""
from v20jbeam_colors import *
from math import comb

def kernel2(a,d,z):
    # b B(a+6b,d+b) / Cs, optional denominator 1-z*T
    # z in [0,Y,1-Y] -> code 0,1,2.
    assert a>=1 and d>=0
    mom=lambda j:rising(1+6*b,j)/rising(1+7*b,j)
    for i in range(d+1):
        j=a-1+i;v=comb(d,i)*(-1)**i
        if z==0:
            yield 0,0,0,mom(j)*v
            continue
        # T^j/(1-z*T) = z^-j/(1-z*T)-sum_{l<j} T^l z^(l-j)
        def orient(m,n):return (n,m) if z==2 else (m,n)
        yield (1,*orient(-j,-1),one*v)
        for l in range(j):yield (0,*orient(l-j,0),-mom(l)*v)

def unsplit():
    out=defaultdict(zero)
    for c,idx,I,p,J,rows in source(p0=(0,2)):
        k=I.count(15)
        z=2 if 9 in J else 1 if 13 in J else 0
        assert set(J)<={5,7,9,13}
        if z==2:assert J==(9,)
        for j,X,D,v,_ in rows:
            x,y,r,e=X
            if z==2:
                x,y=y,x
                D=(D[2],D[3],D[0],D[1],D[4])
            for n,L in enumerate(outside(D)):
                fac=b**j*v*rising(h,n)*[one/h,-one,b][k-n]/h
                A=3+k-e+int(z!=0);B=1+e-n
                for (a,d,l,f,g,t),w in L.items():
                    key=((c,idx,z,A,B),x+2+a,y+2+d,r+1+l,0,-J.count(5),0,f-1,g-1,k-t)
                    out[key]+=w*fac
    return clean(out)

def splitrows():
    T=reduce_both(angles(unsplit()),first_only=True)
    rows=[defaultdict(zero),defaultdict(zero)]
    for ((c,idx,z,A,B),i,(x,y,p)),q in T.items():
        for j,r,t,f in kernel2(A,B,z):
            rows[z==2][(c,idx),i+16*j,(x+r,y+t,p)]+=f*q*b*b
    return list(map(clean,rows))

def base2(rev):
    M=s.Matrix([[0,0],[7,-7]])
    D=s.diag(0,1)
    if rev:M,D=D,M
    R,A=conn();C=boundary(R,A)
    F=[s.kronecker_product(s.eye(2),a)+s.kronecker_product(t,s.eye(16))
       for a,t in zip(A,[M,D,s.zeros(2)])]
    g=gamma_ratio((7,-1),(6,))
    X=[];Y=[]
    for i,c in enumerate(C):
        X.append(c.col_join(c if rev else s.zeros(16,1)))
        Y.append(s.zeros(16,1).col_join(s.zeros(16,1) if rev else sum((C[j]*g[i-j] for j in range(i+1)),s.zeros(16,1))))
        assert ((F[1]-5*s.eye(32))*X[-1]).applyfunc(s.expand).is_zero_matrix
        assert ((F[1]-6*s.eye(32))*Y[-1]).applyfunc(s.expand).is_zero_matrix
    return F,[X,Y]

def solve2():
    groups={}
    for rev,V in enumerate(splitrows()):
        F,C=base2(rev)
        t=reduce_y(V,F)
        print('p02',rev,len(V),len(t),flush=True)
        groups.update(result(F,t,C,(5,6)))
    return groups

def solve3():
    rows={}
    for i in range(3):
        name=results/f'v20jbeam3_rows_{names[i]}.json'
        if not name.exists():direct(i)
        for idx,j,k,pol in json.loads(name.read_text(encoding='utf8')):
            rows[(i,idx),j,k]=list(map(Q,pol))
    return result(final_system(),rows)

def save(p,groups):
    rows=[]
    for c,idx,I,P,J,V in source(p0=p):
        b0=groups[c,idx]
        eps=[-v if k%2==0 else v for k,v in enumerate(b0)]
        rows.append(dict(id=idx,col=c,name=names[c],I=I,edges=P,J=J,count=len(V),
                         b=dict(zip(range(-5,2),b0)),epsilon=eps))
    assert len(rows)==len(groups)
    print('done',p,len(rows),sum(r['count']for r in rows),'extra',[(r['name'],r['id']) for r in rows
        if any(x.has(s.log,s.polylog) or x.free_symbols for x in r['epsilon'])],flush=True)
    dest=results/('v20jbeam_' + ''.join(map(str,p)) + '.json')
    dest.write_text(json.dumps(dict(powers=list(range(-5,2)),rows=rows),indent=1,default=str)+'\n',encoding='utf8')

if __name__=='__main__':
    save((0,2,3),solve3())
    save((0,2),solve2())
