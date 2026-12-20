"""Independent Gauss connection formulas on actual reduced traces before Mellin IBP."""
from v20rv_bquad import *
from v20rv_box import make,reduce
from v20rv_table import combinations

def project(b,s,T,N):
    def J(B,C0,E):
        C1=C(C0)
        p=C1.gamma()*E.gamma()*(B+C1).gamma()*(B+E).gamma()*(B+C1+E).rgamma()
        r=C1.gamma()*E.gamma()*B.gamma()
        t=(B+C1).gamma()*(B+E).gamma()*(-B).gamma()
        return (p*series(C1,E,C1+E+B,N),
                r*series(C1,E,1-B,N),t*series(C1+B,E+B,1+B,N),B)
    def integral(X,f):
        return half**X*sum(t*half**i/(X+i)for i,t in zip(range(N),f))
    def scalar(d,m,a):
        A=2-b-m
        u=sum(d)-A
        q=J(1+a[3]-A,a[2]+1,d[0])
        r=J(1+a[0]-A,a[1]+1,d[2])
        w=integral(u,binom(A-1,N)*q[0]*r[0])
        for i in [1,2]:
            for j in [1,2]:
                x=A+(i-1)*q[3]+(j-1)*r[3]
                w+=integral(x,binom(u-1,N)*q[i]*r[j])
        return w*d[1].gamma()*u.rgamma()*(4+sum(a)-2*A).rgamma()
    vals=defaultdict(lambda:C(0))
    L=4+5*b-s;H=-1-3*b+s
    for c,k,m,a,p,t,g,d,w in T:
        base=w*(4+2*b)**d*s.gamma()*H.rgamma()
        for i,j in combinations(range(3),2):
            l=3-i-j
            if t==j:i,j=j,i
            order=(2-l,2-j,2-i)
            def I(x,y,z):
                ds=[None]*3
                for h,v in zip(order,[L+x,H+y,H+z]):ds[h]=v-p[h]
                return scalar(ds,m,a)
            if l==t:
                d0=I(0,0,0)
                vals[1,c]+=base*d0
                vals[2,c]+=base*(H*d0-s*(I(0,1,0)+I(0,0,1))+s*(s+1)/H*I(0,1,1))
            else:
                vals[0,c]+=base*(H-1)*(I(1,-1,-1)-I(1,-1,0))
    return vals

def run():
    ctx.prec=325
    b=C('.021','.012');s=C('.5','.31')
    cases=[]
    for col in ['FAA','FFA','FFF','FAf']:
        row=[w for w in read()if w[0]==col and len(w[1])==3]
        cases.append(max(row,key=lambda w:w[3][2]))
        cases.append(max(row,key=lambda w:w[2]))
    den,T=reduce(*make(cases))
    W=fastbases(b,s,196)
    def value(p):
        return sum(v*C(s)**int(i)*b**int(j)for (i,j),v in p.terms())
    out=defaultdict(lambda:C(0))
    scale=b.gamma()**2*(2*b).rgamma()/value(den)
    for (z,k,c),q in T.items():out[k,c]+=W[basis.index(z)]*value(q)*scale
    ref=project(b,s,cases,130)
    err={str(k):float(abs(out[k]/v-1))for k,v in ref.items()}
    print('max relative',max(err.values()),flush=True)
    assert max(err.values())<1.e-19
    result=dict(scope='Direct J product without integer shift reduction, s=.50+.31i, b=.021+.012i',cases=cases,relative=err)
    (root/'results/v20rv_bprojection.json').write_text(json.dumps(result,indent=1,default=str)+'\n',encoding='utf-8')
if __name__=='__main__':run()

