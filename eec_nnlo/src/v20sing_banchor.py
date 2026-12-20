"""Univariate local log series for the Bqq anchor. All intervals have
already been reduced to iterated integrals. No phase-space quadrature."""
from v20sing_bfiberk import *
from v20sing_gsolve import g_values,C,S,P,ctx,psum,end_primitive,as_poly,R
from flint import fmpq_poly as Poly
from math import prod

def key(k):
    b,w=k
    return b,tuple(w)
def Xq(k,z):return k,z*k*(1-k)/(1-z*k)
def polynomial(F,x,r):
    C0=Poly()
    for (j,h,l,*_),v in F.terms():C0[int(j)]+=v*x**int(h)*r**int(l)
    return C0
def value(r,t,x,q):
    return polynomial(r.num,x,q)(t)/polynomial(r.den,x,q)(t)

def anchor(idx,keys,x,q0,t0):
    V={a:R(value(flip(d),t0,x,q0))for a,d in hats[idx].items()if any(a in w for b,w in keys)}
    G=g_values(V,[w for b,w in keys],ctx.cap)
    A=R(t0*q0).log()
    B=R(t0).log()
    M=R((1-t0)*(1-t0*q0)).log()
    D=R(t0).polylog(2)-R(t0*q0).polylog(2)+(A+B)*R((1-t0)/(1-t0*q0)).log()/2
    P0={'1':1,'A':A,'B':B,'M':M,'Z':A*B,'C':D}
    return {k:G[k[1]]*P0[k[0]] for k in keys}

class TA:
    def __init__(self,idx,table,k,z):
        x,q0=Xq(k,z)
        self.idx=idx;self.x=x;self.q=q0
        keys={key(i[-1])for i in table['states']}
        links=connectionX(idx,keys)
        self.keys=sorted(links,key=weight)
        self.links=links
        self.forms={}
        for h in {s for row in links.values()for j,s,c in row}:
            f=polynomial(parse(h).num,x,q0)
            if f.degree()<1:continue
            self.forms[h,0]=(as_poly(f.derivative().coeffs()),as_poly(f.coeffs()))
        self.outputs=[]
        for i,row in enumerate(table['states']):
            if row[0]=='b':continue
            h,n=row[1:3]
            f=polynomial(parse(h).num,x,q0)
            assert f.degree()>=1
            g=Poly([1]) if f.degree()==2 and n else f.derivative()
            self.forms[h,n]=as_poly(g.coeffs()),as_poly(f.coeffs())
            self.outputs.append((i,h,n,key(row[-1])))
        self.states=table['states']
        self.poles=[complex(v)for a,f in self.forms.values()for v in f.complex_roots()]
    def init(self,x0):
        start=anchor(self.idx,self.keys,self.x,self.q,x0)
        start.update({i:C(0) for i,h,n,k in self.outputs})
        return start
    def move(self,a,d,start,final=False):
        u=P([a,d]);U=S([0,1])
        coeff={}
        for key0,(g,f) in self.forms.items():
            den=f(u).coeffs()
            top=S(g(u).coeffs())*d
            if final and den[0].contains(0):
                den=den[1:]
            elif final:top*=U
            coeff[key0]=top/S(den)
        Y={}
        for i in self.keys:
            V=[S([])]
            for j,h,c in self.links[i]:
                if (h,0)not in coeff:continue
                for n,y in enumerate(Y[j]):
                    if n==len(V):V.append(S([]))
                    V[n]+=y*coeff[h,0]*c
            if final:
                Y[i]=end_primitive(V,start[i]) if self.links[i] else [S([start[i]])]
            else:Y[i]=[V[0].integral()+start[i]]
        for i,h,n,k in self.outputs:
            V=[y*coeff[h,n]for y in Y[k]]
            if final:Y[i]=end_primitive(V,start[i])
            else:Y[i]=[V[0].integral()+start[i]]
        if final:
            log=-((d if a==0 else -d).log())
            return {i:sum(f[0]*log**j for j,f in enumerate(F)) for i,F in Y.items()}
        return {i:psum(V[0])for i,V in Y.items()}
    def reach(self,x0,start,side):
        x=float(x0)
        radius=min(abs(side-h)for h in self.poles if abs(side-h)>1.e-13)
        target=side+(1-2*side)*min(.24,.45*radius)
        if abs(target-side)>=abs(x-side):target=x
        while abs(target-x)>1.e-14:
            r=min(abs(x-h)for h in self.poles)
            b=x+(1-2*side)*(-min(abs(x-target),.45*r))
            start=self.move(C(x),C(b)-C(x),start)
            x=b
        return self.move(C(side),C(x)-side,start,True)
    def calc(self,x0=Q(1,2)):
        start=self.init(x0)
        ends=[self.reach(x0,start,side)for side in (0,1)]
        return [(ends[1][i]-ends[0][i]if a[0]=='U'else ends[a[1]][key(a[-1])]) for i,a in enumerate(self.states)]

def contract(table,init,k,z):
    return sum(init[i]*value(unpack(n,d),0,k,z)for i,n,d in table['weights'])
def kcheck(idx,k,z,n=78,dps=100):
    ctx.cap=n;ctx.dps=dps
    table=load('bk'+str(idx))
    st=time.perf_counter()
    phi=TA(idx,table,k,z)
    b=phi.calc()
    ans=contract(table,b,k,z)
    print(idx,'initial',time.perf_counter()-st,ans,flush=True)
    h=Q(1,10**9)
    a=TA(idx,table,k+h,z).calc()
    c=TA(idx,table,k-h,z).calc()
    d=[value(unpack(*w),0,k,z)for w in table['pool']]
    T=[]
    for i,row in enumerate(table['matrix']):
        v=sum(b[j]*d[e]for j,e in row)
        diff=(a[i]-c[i])/(2*h)
        T.append((float(abs(v-diff)/(1+abs(v))),i))
    print('check',sorted(T,reverse=True)[:6],time.perf_counter()-st,flush=True)
    for v,i in sorted(T,reverse=True)[:3]:
        print(table['states'][i],flush=True)
    return ans,max(T)
if __name__=='__main__':
    for idx in (0,1):kcheck(idx,Q(2,5),Q(1,2))
