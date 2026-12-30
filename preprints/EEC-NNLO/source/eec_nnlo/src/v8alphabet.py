"""Three primitive functions suffice for the nine moving divisors.
Use the undisturbed elliptic periods as initial data and as a cross-check only.
"""
from v8period import *
from v8trace import X,embed,P,system
from flint import acb_series as S
def aa(f,w):
    y=w*0
    for a in reversed(f.coeffs()):y=y*w+acb(a)
    return y
def pol(f):
    assert f.degrees()[0]<=0 and f.degrees()[2]<=0
    return P([f[0,i,0] for i in range(f.degrees()[1]+1)])
def vpol(f):
    assert f.degrees()[1]<=0 and f.degrees()[2]<=0
    return P([f[i,0,0] for i in range(f.degrees()[0]+1)])
def coeff(f,i):return pol(R.from_dict({e[:2]+(0,):a for e,a in f.terms() if e[2]==i}))
def arr(p):return list(map(str,p.coeffs()))
def squarefree(p):return p.gcd(p.derivative()).degree()==0
s=P([0,1])
def curves(W,i):
    _,f,g,_=system(sample())
    c=W.t0+sample()[-1][0]
    G=f*g;k=G[3]/2
    if i==0:
        h=None;d=G(c-s);V=(c-s)**2+k*(c-s)
    else:
        H=W.g.compose(v,t*(X if i==1 else 1-c+t-X),t)/t
        assert H.discriminant(1)==embed(G)
        a,b,e=h=[coeff(H,j) for j in (2,1,0)]
        assert a[1]==-1 and b[2]==1 and b[1]+2*a[0]==-k
        d=b*b-4*a*e
        V=b+e[1]
        # exact rational differential identities for the sum and difference
        assert -b+k*a==-a*a-b(a[0])
        assert b*b-2*a*e-k*a*b==a*d.derivative()/2+d+2*V*a*a
    assert d.degree()==4 and squarefree(d)
    return c,G,h,d,V
def param(W,i,j):
    # s = numerator / denominator. j=0,1,2 gives i-only, j-only, both measured legs.
    m=(12,20,24)[i]+j+1
    p=W.mm[m]/t if i==0 else W.mm[m].compose(v,t*(X if i==1 else 1-sample()[-1][0]-W.t0+t-X),t)/t
    if i==0:p=p.compose(v,X,W.t0+sample()[-1][0]-X)
    a=vpol(-p.subs({1:0}));b=vpol(p.derivative(1))
    r=a.gcd(b)
    return m,a//r,b//r
def pull(a,b,d):
    return sum(x*a**j*b**(4-j) for j,x in enumerate(d.coeffs()))
def structural():
    W=Full(sample());obj=[]
    for i in range(3):
        c,G,h,d,V=curves(W,i)
        info=dict(index=i,delta=arr(d),V=arr(V),h=[arr(z) for z in h] if h else None,maps=[])
        for j in range(3):
            m,a,b=param(W,i,j)
            l=pull(a,b,d)
            assert l.degree()==(8 if j==2 else 4) and squarefree(l)
            row=dict(mask=m,n=arr(a),d=arr(b),radicand=arr(l),genus=l.degree()//2-1)
            if j==2:
                d3=(a[1]-s*b[1])**2-4*(a[0]-s*b[0])*(a[2]-s*b[2])
                assert (d*d3).degree()==6 and squarefree(d*d3)
                row.update(second_quotient=arr(d*d3))
                if not i:
                    D=system(sample())[-1]
                    assert (d3(c-s)*D[2]==D*d3[2])
            info['maps'].append(row)
        obj.append(info)
    return obj
def continue_Z(d,V,Z,x,M0,C,N=112):
    # Re-expand the regular branch along a path in Re(s)<=0. No global root choice.
    if abs(x)<arb('1e-65'):return Z,0
    zz=acb(0);n=0
    roots=[p for p,j in d.complex_roots()]
    for target in (x*acb('0.5','0.3'),x):
        while True:
            dist=min(abs(zz-p) for p in roots)
            last=abs(target-zz)<dist*arb('.34')
            end=target if last else (zz+(target-zz)/abs(target-zz)*dist*arb('.32')).mid()
            arg=S([zz,end-zz],prec=N)
            q=(aa(d,arg)/aa(d,zz)).sqrt()
            series=(Z+((end-zz)*(aa(V,arg)*M0-C)/(aa(d,zz)*q)).integral())/q
            Z=sum(series[k] for k in range(N)).mid()
            zz=end;n+=1
            assert n<600
            if last:break
    return Z,n
class Forward(Ell):
    def __init__(self):
        super().__init__()
        self.initial=[]
        self.W=Full(sample());self.M0=self.M[0]
        self.steps=0;self.err=arb(0)
        for i in range(3):
            c,G,h,d,V=curves(self.W,i)
            self.C=self.M[2]+arb(G[3]/2)*self.M[1]
            if not i:
                z=Ell.moments(self,acb(c),1)[1];const=None
            else:
                a,b,e=h
                u=acb(d[0]).sqrt()
                U=[]
                for sign in (1,-1):
                    p=(-acb(b[0])+sign*u)/(2*a[0])
                    y=-p*p+b[1]*p+e[1]
                    U.append(y*Ell.moments(self,p,1)[1])
                const=sum(U)+self.M0*b(a[0])/a[0]
                z=((U[0]-U[1])/u-self.M0/a[0])/2
            self.initial.append((z,const))
    def prepare(self,e):
        self.points=[];self.svals=[]
        for i in range(3):
            c,G,h,d,V=curves(self.W,i)
            z,const=self.initial[i]
            for j in range(3):
                mask,r,l=param(self.W,i,j)
                x=acb(r(e)/l(e))
                Z,n=continue_Z(d,V,z,x,self.M0,self.C)
                self.steps+=n
                self.svals.append((mask,x.real.str(14),Z.real.str(25)))
                if not i:self.points.append((acb(c)-x,Z))
                else:
                    a,b,g=h;A=aa(a,x);u=aa(d,x).sqrt()
                    even=const-self.M0*(x+b(a[0])/A)
                    odd=u*(2*Z+self.M0/A)
                    for sign in (1,-1):
                        p=(-aa(b,x)+sign*u)/(2*A)
                        y=-p*p+aa(b.derivative(),x)*p+g[1]
                        self.points.append((p,(even+sign*odd)/(2*y)))
        assert len(self.points)==15
        for p,J in self.points:
            original=Ell.moments(self,p,1)[1]
            err=abs(J-original)/(1+abs(original))
            self.err=self.err.max(err)
            assert err<arb('1e-40'),(p.str(10),J.str(10),original.str(10),err.str(10))
def run():
    ctx.prec=400;ctx.cap=115
    data=structural()
    a=Forward()
    output=dict(model=data,initial=[[u.real.str(48),w.real.str(48) if w is not None else None] for u,w in a.initial],checks={})
    for e in (Q(1,1000),Q(3,8),Q(9,10)):
        a.prepare(e)
        output['checks'][str(e)]=a.svals
        log(e,a.steps,a.err.str(10))
    output['crosscheck_error']=a.err.upper().str(10)
    output['note']='Taylor transport cross-check, not an interval certificate for truncation. See v8period for independent certified integral.'
    return output
if __name__=='__main__':
    (root/'results/v8alphabet.json').write_text(json.dumps(run(),indent=1)+'\n')
