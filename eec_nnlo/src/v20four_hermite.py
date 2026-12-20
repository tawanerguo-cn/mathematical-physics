"""Final, triangular Hermite matrix reduction. Any rational 0<z<1
at which the ten alphabet polynomials are square-free and coprime.
For parametric z the same 43x43 inverse over Q(z) defines the result.
Writes only the half-angle verification instance when run as a script."""
from v20four_k import jsonload,parse,unpack,variable,Q,root,Counter,defaultdict,json,gzip,time
from flint import fmpq_mat as Mat, fmpq_poly as Poly
from math import prod

def setup(d):
    lookup=set()
    q=Counter({s:1 for s in d['connection_polys']})
    n=0
    for c in d['weights']:
        for i,p,r in c:
            n=max(n,max(v[0][1] for v in p)-max(v[0][1] for v in r))
            tag=str(r)
            if tag in lookup:continue
            lookup.add(tag)
            for f,a in unpack(p,r).den.factor()[1]:
                if f.degrees()[1]:q[variable(f)]=max(q[variable(f)],int(a))
    return q,n
def poly(P,z):
    t=Poly()
    for e,c in P.terms():t[int(e[1])]+=c*z**int(e[2])
    return t
def her(d,z):
    st=time.monotonic()
    powers,n=setup(d)
    p={s:poly(parse(s).num,z) for s in powers}
    D=prod(p.values())
    L=prod(f**(powers[s]-1)for s,f in p.items())
    assert D.gcd(D.derivative()).is_constant()
    logA={s:(D//f)*f.derivative()for s,f in p.items()}
    h=D.degree();l=L.degree();m=h+l+n
    basis=[j for j in range(m-h+2)if j!=l]
    Y=Poly([0,1])
    B=(D*L.derivative())//L
    cols=[(Y**j).derivative()*D-B*Y**j for j in basis]+[L*Y**j for j in range(h)]
    mat=Mat([[c[i]for c in cols] for i in range(m+1)])
    inv=mat.inv()
    assert inv*mat==Mat([[int(i==j)for j in range(m+1)]for i in range(m+1)])
    J=D*L
    fac={}
    deg=[len(l)+2*len(dd)+len(w) for l,dd,w in d['states']]
    output=[]
    def rational(p):
        a=[Poly()for i in range(4)]
        for (u,j,g,b),v in p:
            assert u==0
            a[b][j]+=Q(v)*z**g
        return a
    for color,row in enumerate(d['weights']):
        N=defaultdict(Poly)
        for i,v,w in row:
            key=str(w)
            if key not in fac:
                a=rational(w)
                assert not any(a[1:])
                fac[key],r=divmod(J,a[0])
                assert not r
            for j,p0 in enumerate(rational(v)):
                if p0:N[i,j]+=p0*fac[key]
        col=[]
        for delta in range(3,-1,-1):
            targets=[k for k in N if deg[k[0]]==delta and N[k]]
            for start in range(0,len(targets),64):
                block=targets[start:start+64]
                V=Mat([[N[i][a]for i in block] for a in range(m+1)])
                sol=inv*V
                for idx,(i,j)in enumerate(block):
                    A=Poly()
                    for u,q0 in enumerate(basis):A[q0]=sol[u,idx]
                    R=Poly([sol[u+len(basis),idx]for u in range(h)])
                    assert N[i,j]==D*A.derivative()-B*A+L*R
                    if A:
                        for k,s,c in d['matrix'][i]:
                            assert deg[k]==delta-1
                            N[k,j]-=c*A*logA[s]
                    col.append([i,j,list(map(str,A.coeffs())),list(map(str,R.coeffs()))])
        output.append(col)
        print('color',color,len(col),'elapsed',round(time.monotonic()-st,2),flush=True)
    return dict(z=str(z),dimension=m+1,powers=powers,excess=n,denominator=list(map(str,D.coeffs())),
                boundary_denominator=list(map(str,L.coeffs())),rows=output)
if __name__=='__main__':
    doc=her(jsonload('k'),Q(1,2))
    print('dimension',doc['dimension'])
    with gzip.GzipFile(str(root/'results/v20four_hermite.json.gz'),'wb',mtime=0)as f:
        f.write(json.dumps(doc,separators=(',',':')).encode())
