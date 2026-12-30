"""Fast univariate evaluation of the Bqq function, via rational and
quadratic differential kernels. Both endpoint series are regular singular."""
from v20sing_banchor import *
from v20four_hermite import poly
import sys

def gauge(state):
    if state[0]!='U' or not state[2] or not state[1].startswith('t^2'):return 0
    return 3 if state[1].startswith('t^2*z^2')else 2
def wgt(s):
    return int(s[0]=='U')+weight(s[-1])
def to_poly(W,z):
    a=unpack(*W)
    f,g=poly(a.num,z),poly(a.den,z)
    h=f.gcd(g)
    return f//h,g//h
def group(table,z,G):
    D=Poly([1]);terms=[];q=Poly([0,z,-z]);h=Poly([1,-z])
    for i,num,den in table['weights']:
        f,g=to_poly([num,den],z)
        m=G[i]
        if m:f*=h;g*=q;m-=2
        D*=g//D.gcd(g)
        terms.append((i,m,f,g))
    return as_poly(D.coeffs()),[(i,m,as_poly((f*(D//g)).coeffs())) for i,m,f,g in terms]
def shift(a):
    i=0
    while i<len(a) and a[i].contains(0):i+=1
    return i,a[i:]
class BK:
    def __init__(self,idx,table,z):
        self.z=z;self.tab=table;self.idx=idx
        self.states=table['states']
        self.G=G=list(map(gauge,self.states))
        self.order=sorted(range(len(G)),key=lambda i:wgt(self.states[i]))
        self.links=[[(j,r,G[i]-G[j])for j,r in row if j!=i]for i,row in enumerate(table['matrix'])]
        assert all(wgt(self.states[j])<wgt(self.states[i])for i,row in enumerate(self.links)for j,r,p in row)
        self.pool=[tuple(as_poly(u.coeffs())for u in to_poly(v,z))for v in table['pool']]
        self.D,self.top=group(table,z,G)
        self.poles=list({complex(x)for s in table['powers'] for x,m in poly(parse(s).num,z).complex_roots()})
    def eval_point(self,k):
        Z=TA(self.idx,self.tab,k,self.z)
        init=Z.calc()
        r=C(Xq(k,self.z)[1]).sqrt()
        return [c*r**n for c,n in zip(init,self.G)]
    def step(self,a,d,start,final=False):
        K=P([a,0,d] if final else [a,d])
        K0=S(K.coeffs())
        z=C(self.z)
        if final:
            q= d*z*(1-K0)/(1-z*K0) if a==0 else -d*z*K0/(1-z*K0)
        else:q=z*K0*(1-K0)/(1-z*K0)
        rootq=q.sqrt()
        inv={0:S([1]),1:rootq,-1:rootq.inv(),2:q,-2:q.inv(),3:q*rootq,-3:(q*rootq).inv()}
        L=S([0,1])
        @lru_cache(None)
        def coeff(r,p):
            f,g=self.pool[r]
            F=f(K).coeffs()
            if not F:return S([])
            D=g(K).coeffs()
            if not final:return S(F)/S(D)*inv[p]*d
            h,F=shift(F);s,D=shift(D)
            n=h-s+2+p
            assert n>=0,(r,p,h,s)
            return S(F)/S(D)*inv[p]*2*d*L**n
        Y={}
        for i in self.order:
            M=[S([])]
            for j,r,p in self.links[i]:
                H=coeff(r,p)
                for w,v in enumerate(Y[j]):
                    if w==len(M):M.append(S([]))
                    M[w]+=H*v
            if not final:Y[i]=[M[0].integral()+start[i]]
            elif self.links[i]:Y[i]=end_primitive(M,start[i])
            else:Y[i]=[S([start[i]])]
        A=[S([])]
        for i,m,F in self.top:
            H=S(F(K).coeffs())
            if m:H*=inv[-1]
            if final and not m:H*=L
            for j,v in enumerate(Y[i]):
                if j==len(A):A.append(S([]))
                A[j]+=H*v
        D=self.D(K).coeffs()
        if not final:
            return [psum(Y[i][0])for i in range(len(Y))]+[start[-1]+psum((A[0]/S(D)*d).integral())]
        s,D=shift(D)
        vals=[2*d*v/S(D)for v in A]
        bad=max((float(abs(f[j]).upper()) for f in vals for j in range(s)),default=0.)
        ans=start[-1]
        for w,f in enumerate(vals):
            fac=(-1)**w*factorial(w)
            ans-=sum((f[j]*fac/(j-s+1)**(w+1)for j in range(s,ctx.cap)),C(0))
        return ans,bad
    def go(self,k,init,side,sign=1):
        center=float(k)+0j
        r=min(abs(side-t) for t in self.poles if abs(side-t)>1.e-15)
        near=min(.18,.32*r)
        target=side+(1-2*side)*near+1j*.23*near*sign
        start=init+[C(0)]
        steps=0
        for goal in (center+.17j*sign,target):
            while abs(center-goal)>1.e-14:
                rad=min(abs(center-t)for t in self.poles)
                if rad<1.e-16:raise ArithmeticError('anchor on a collision')
                delta=goal-center
                nex=center+delta*min(1.,.46*rad/abs(delta))
                start=self.step(C(center),C(nex)-C(center),start)
                center=nex
                steps+=1
        cap=ctx.cap
        ctx.cap=2*cap
        out,bad=self.step(C(side),C(center)-side,start,True)
        ctx.cap=cap
        return out,bad,steps

def run(num=1,den=2,n=52,dps=82,sign=1,part=-1,raw=False):
    assert 0<num<den
    ctx.cap=n;ctx.dps=dps
    z=Q(num,den)
    st=time.perf_counter()
    data=[];tot=C(0)
    for idx in ([0,1]if part<0 else [part]):
        table=load('bk'+str(idx))
        B=BK(idx,table,z)
        k=max([Q(j,16)for j in range(4,13)],key=lambda k:min(abs(float(k)-x)for x in B.poles))
        if not raw:print('start',idx,k,len(B.poles),time.perf_counter()-st,flush=True)
        init=B.eval_point(k)
        if not raw:print('anchor',time.perf_counter()-st,flush=True)
        left,x0,n0=B.go(k,init,0,sign)
        if not raw:print('left',x0,n0,time.perf_counter()-st,flush=True)
        right,x1,n1=B.go(k,init,1,sign)
        H=right-left
        assert H.is_finite()
        if not raw:print('right',x1,n1,idx,H.real.str(36),H.imag.str(4),time.perf_counter()-st,flush=True)
        data.append(dict(part=idx,point=str(k),steps=[n0,n1],endpoint_negative_power=[x0,x1],real=H.real.str(42),imag=H.imag.str(12)))
        tot+=H
    if raw:return tot
    out=dict(z=str(z),order=n,dps=dps,sign=sign,parts=data,real=tot.real.str(46),imag=tot.imag.str(14),seconds=time.perf_counter()-st)
    print('sum',out['real'],out['imag'],flush=True)
    return out
def stripped_Bqq(z,n=60,dps=92,sign=1):
    """Bqq coefficient stripped of a_s^3*kappa, in dz.
    The returned acb tracks arithmetic on the local series, not their tails.
    Call with decimal strings or exact fractions to specify the angle."""
    from fractions import Fraction
    z=Fraction(str(z))
    if not 0<z<1:raise ValueError('expected 0 < z < 1')
    return run(z.numerator,z.denominator,n,dps,sign,raw=True)
if __name__=='__main__':
    obj=run(*map(int,sys.argv[1:]))
    label='v20sing_Bqq_'+obj['z'].replace('/','_')+'_'+str(obj['order'])+'_'+str(obj['sign'])
    if len(obj['parts'])==2:(root/'results'/(label+'.json')).write_text(json.dumps(obj,indent=1)+chr(10),encoding='utf-8')



