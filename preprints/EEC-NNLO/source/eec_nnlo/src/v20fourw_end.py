"""Triangular Hermite reduction in detector energy k. The transposed
Gauss-Manin matrix raises the rational coefficient's b-order by one."""
from v20fourw_t import getweights,unpack,get,basis
from v20fourw_transport import specialize,read
from v20four_hermite import Mat,Poly,Q,parse,poly,setup,root,prod,json,gzip,time,defaultdict,Counter
from v20four_k import variable
from functools import lru_cache
import sys

def channels():
    data={'matrix':[],'weights':[[]for _ in basis],'connection_polys':[]}
    polys=set()
    for n,j in enumerate((0,1,5)):
        d=get(j)
        a=n*260
        block=[[]for _ in range(260)]
        for i,k,s,w in d['matrix']:
            polys.add(s)
            block[i].append([a+k,s,Q(w)])
        data['matrix'].extend(block)
    for i in range(len(basis)):
        d=getweights(i)
        for n,j in enumerate((0,1,5)):
            data['weights'][i].extend([[260*n+k,p,r]for k,p,r in d[str(j)]])
    data['connection_polys']=sorted(polys)
    return data

def hermite(data,z):
    st=time.monotonic()
    d=specialize(data,z)
    powers,n=setup(d)
    p={s:poly(parse(s).num,z)for s in powers}
    D=prod(p.values())
    L=prod(f**(powers[s]-1)for s,f in p.items())
    assert D.gcd(D.derivative()).is_constant()
    logA={s:(D//f)*f.derivative()for s,f in p.items()}
    h=D.degree();l=L.degree();m=h+l+n
    basis0=[j for j in range(m-h+2)if j!=l]
    Y=Poly([0,1]);B=(D*L.derivative())//L
    cols=[(Y**j).derivative()*D-B*Y**j for j in basis0]+[L*Y**j for j in range(h)]
    mat=Mat([[c[i]for c in cols]for i in range(m+1)])
    inv=mat.inv()
    assert inv*mat==Mat([[int(i==j)for j in range(m+1)]for i in range(m+1)])
    J=D*L
    print('Hermite dimension',m+1,'L',l,'D',h,'letters',len(powers),flush=True)
    output=[];fac={}
    def rational(p):
        a=[Poly()for _ in range(5)]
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
            for j,v0 in enumerate(rational(v)):
                if v0:N[i,j]+=v0*fac[key]
        col=[]
        for j in range(5):
            targets=[i for i,h0 in N if h0==j and N[i,h0]]
            for start in range(0,len(targets),64):
                group=targets[start:start+64]
                V=Mat([[N[i,j][a]for i in group]for a in range(m+1)])
                sol=inv*V
                for idx,i in enumerate(group):
                    A=Poly()
                    for u,q0 in enumerate(basis0):A[q0]=sol[u,idx]
                    R=Poly([sol[u+len(basis0),idx]for u in range(h)])
                    assert N[i,j]==D*A.derivative()-B*A+L*R
                    if A and j<4:
                        for r,s,c in d['matrix'][i]:
                            N[r,j+1]-=c*A*logA[s]
                    col.append([i,j,list(map(str,A.coeffs())),list(map(str,R.coeffs()))])
        output.append(col)
        print('color',color,len(col),'elapsed',round(time.monotonic()-st,1),flush=True)
    return d,dict(z=str(z),dimension=m+1,powers=powers,excess=n,denominator=list(map(str,D.coeffs())),
                boundary_denominator=list(map(str,L.coeffs())),rows=output)

def run(num=1,den=2):
    d,h=hermite(channels(),Q(num,den))
    with gzip.GzipFile(str(root/f'results/v20fourw_h5_{num}_{den}.json.gz'),'wb',mtime=0)as fp:
        fp.write(json.dumps(h,separators=(',',':')).encode())

if __name__=='__main__':run(*map(int,sys.argv[1:]))
