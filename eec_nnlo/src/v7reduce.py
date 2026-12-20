"""Energy IBP over Q(v,epsilon). Exact certificate and regular first-order DE basis."""
from v7energy import *
import gzip
def mul(y,a):
    z=defaultdict(P)
    for (f,j,k),p in y.items():
        if p:
            for i,c in enumerate(a.coeffs()):
                if c:z[f,j,k+i]+=c*p
    return z
def add(dst,src,sign=1):
    for k,x in src.items():
        if x:dst[k]+=sign*x
def connection(H,phi=None):
    if phi is None:return H,2*H.derivative(),2
    return H*phi,3*H.derivative()*phi-H*phi.derivative(),1+phi.degree()
def deriv(t,H,phi=None):
    B,A,_=connection(H,phi)
    # W^{-1} d_v(W U T); T specified in terms of (polynomial)/(power of f).
    out=defaultdict(P)
    for (f,j,k),p in t.items():
        if not p:continue
        F=P(list(f)) if f else one
        n=U*p
        addfrac(out,{k:B*(F*n.derivative()-j*F.derivative()*n),k+1:F*p*(U*A-2*B*U.derivative())},B*F**(j+1))
    return out
def hermite(y,H,phi=None):
    B,A,inf=connection(H,phi)
    hk=key(H.factor()[1][0][0]);den=one;primitive=defaultdict(P);a=defaultdict(P,y)
    charges=Counter({hk:2 if phi is None else 3})
    if phi is not None:
        for f,j in phi.factor()[1]:charges[key(f)]-=j
    todo=sorted({(f,j) for (f,j,k),p in y.items() if p and j>1},key=lambda x:(x[0]==hk,x[0],-x[1]))
    for f in sorted(set(f for f,j in todo),key=lambda t:(t==hk,t)):
        F=P(list(f))
        g,x,_=(U*F.derivative()).xgcd(F)
        assert g==one
        for j in range(max(j for t,j in todo if f==t),1,-1):
            t={(f,j-1,k):b*x%F for (i,l,k),b in a.items() if b and i==f and l==j}
            if not t:continue
            d=P([1-j,charges[f]])
            den*=d;primitive=mul(primitive,d);a=mul(a,d)
            add(primitive,t);add(a,deriv(t,H,phi),-1)
            assert not any(b for (i,l,k),b in a.items() if i==f and l==j)
    m=max([b.degree() for (i,j,k),b in a.items() if not j]+[0])
    for j in range(m,0,-1):
        t={((),0,k):v**(j-1)*b[j] for (i,l,k),b in a.items() if not l and b[j]}
        if not t:continue
        d=P([-j-1,inf])
        den*=d;primitive=mul(primitive,d);a=mul(a,d)
        add(primitive,t);add(a,deriv(t,H,phi),-1)
    assert all((j==1 and b.degree()<len(f)-1 or j==0 and b.degree()==0) and (not f or f[0]*sum(f)>0)
               for (f,j,k),b in a.items() if b)
    return den,a,primitive
def check(y,H,d,a,t,phi=None):
    B,A,_=connection(H,phi)
    # Recompute by clearing the common denominator, independent of CRT.
    powers=Counter()
    for z in (y,t,a):
        for (f,j,k),b in z.items():
            if f and b:powers[f]=max(j,powers[f])
    L=prod((P(list(f))**j for f,j in powers.items()),start=one)
    def lift(out):
        m=defaultdict(P)
        for (f,j,k),p in out.items():
            if p:m[k]+=p*(L//P(list(f))**j if j else L)
        return m
    lhs=lift(mul(y,d));rhs=lift(a)
    T=lift(t)
    for k,p in rhs.items():lhs[k]-=p
    for k in set(lhs)|set(T)|{i+1 for i in T}:
        N=U*T[k]
        assert lhs[k]*B*L==B*(L*N.derivative()-L.derivative()*N)+T[k-1]*L*(U*A-2*B*U.derivative())
    assert d(0)
def basis(a):
    return {(f,i) for (f,j,k),p in a.items() for i,c in enumerate(p.coeffs()) if c}
def collapsed(n):
    dst=defaultdict(lambda:defaultdict(P));detail={};total=0
    for src in (['UV'] if n==4 else ['RRq','RRs','RRi','RRg']):
        obj=json.load(gzip.open(root/('results/v7energy_'+src+'.json.gz')))
        assert len(obj['pairs'])==n*(n-1)//2
        total+=obj['blocks']*len(obj['pairs'])
        shp=Fibre((0,1),*sample(n))
        assert obj['fibre']==list(map(str,[shp.z,shp.S]))
        for pair,parts in obj['pairs'].items():
            for c,data in parts.items():
                y=decode(data)
                assert all((not j or f[0]*sum(f)>0) for f,j,k in y)
                dy,ay,ty=hermite(y,shp.H)
                check(y,shp.H,dy,ay,ty)
                add(dst[c],y)
                detail[src+'_'+pair+'_'+c]=len(basis(ay))
    return dst,total,detail
def compute(n):
    mp.dps=60;shp=Fibre((0,1),*sample(n));H=shp.H
    dest,total,detail=collapsed(n);allb=set()
    obj={'blocks_including_pairs':total,'sizes':detail,'shape':[str(x) for x in sample(n)[:2]],'n':n,'colors':{}}
    for c,y in dest.items():
        d,a,t=hermite(y,H)
        check(y,H,d,a,t)
        allb.update(basis(a))
        result={}
        for e in [Q(0),Q(-1,3)]:
            val=fred(a,H,e)/real(d(e))
            other=integral(y,H,e)
            err=abs(other-val)/(1+abs(other))
            assert err<mp.mpf('1e-42'),(n,c,e,val,other)
            result[str(e)]={'vint':mp.nstr(val,48),'scaled_error':mp.nstr(err,5),
                'with_outer_measure':mp.nstr(val*shp.outer(real(e)),48)}
        obj['colors'][c]={'D':list(map(str,d.coeffs())),'simple':encode(a),'primitive':encode(t),'size':len(basis(a)),'values':result}
        print(n,c,len(basis(a)),d,result['0']['with_outer_measure'],result['-1/3']['scaled_error'],flush=True)
    obj['size_union']=len(allb);print(n,'total',total,'union',len(allb),'certificates',len(detail)+len(dest),flush=True)
    (root/('results/v7energy%d.json'%n)).write_text(json.dumps(obj,indent=1,sort_keys=True)+'\n')
if __name__=='__main__':
    for n in sys.argv[1:]:compute(int(n))
