# SPDX-License-Identifier: GPL-3.0-or-later
"""Six-colour finite RV kernel, in three azimuth charts with the same detector labels."""
from v20virt_blocks import read,letters,pairs,Q,prod,permutations,lru_cache,orbit,defaultdict
from v20sing_fphi import point_chart,Integrator,split,P,R,Jet,ctx,one,X,rat
from flint import fmpq_mpoly_ctx
from itertools import combinations
from math import comb
import time
const=('1',)
class Line:
    """One rational coefficient for every weight-0, 1, 2 form."""
    def __init__(self,v=0,d=one):
        if isinstance(v,Line):self.v=v.v;return
        if isinstance(v,dict):self.v=v
        else:self.v={const:(v*one,d)}if v else {}
    def __add__(self,y):
        if not isinstance(y,Line):y=Line(y)
        w=self.v.copy()
        for k,(p,q)in y.v.items():
            if k in w:
                a,b=w[k]
                if q==b:p+=a
                else:
                    p,q=p*b+a*q,b*q
                    g=p.gcd(q)
                    p//=g;q//=g
            if p:w[k]=p,q
            else:w.pop(k,None)
        return Line(w)
    __radd__=__add__
    def __neg__(self):return Line({k:(-a,b)for k,(a,b)in self.v.items()})
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return (-self)+y
    def __mul__(self,y):
        if not isinstance(y,Line):y=Line(y)
        if not self.v or not y.v:return Line()
        if set(y.v)!={const}:return y*next(iter(self.v.values()))[0]/next(iter(self.v.values()))[1] if set(self.v)=={const}else self._product(y)
        p,q=y.v[const]
        return Line({k:(a*p,b*q)for k,(a,b)in self.v.items()})
    __rmul__=__mul__
    def _product(self,y):
        out=Line()
        for (f,i),(a,b)in self.v.items():
            for (g,j),(p,q)in y.v.items():
                assert f==g=='L'
                out+=Line({('P',)+tuple(sorted((i,j))):(a*p,b*q)})
        return out
    def __truediv__(self,y):
        if isinstance(y,Line):
            assert set(y.v)=={const}
            p,q=y.v[const]
        else:p,q=one*y,one
        assert p
        return Line({k:(a*q,b*p)for k,(a,b)in self.v.items()})
    def __rtruediv__(self,y):return Line(y)/self
    def __pow__(self,k):
        if k==2:return self*self
        if k==0:return Line(1)
        assert set(self.v)=={const}
        a,b=self.v[const]
        return Line(a**k,b**k)

def marker(*args):return Line({tuple(args):(one,one)})
def name(a):return ''.join(sorted(a))
def chart(t):
    # Every non-rational dependence on a three-mass triangle is tied to
    # one complementary pair. Keep each Gram-regular box with its triangle.
    f,*a=t
    if (f.startswith('lc')and len(a)==2 and len(a[0])==2) or (
         f.startswith('ld')and f!='ld0'and len(a[-1])==2):
        pair=a[0]if f.startswith('lc')else name(a[0]+a[1])
        return pair if '1'in pair else name(set('1234')-set(pair))
    return '12'
def invariants(d):
    return {k:sum((d['s'+h]for h in pairs if set(h)<=set(k)),P())for k in letters}
def formula(D):
    S={k:Line(v)for k,v in D.items()}
    def L(t):return marker('L',t)if len(t)<4 else Line()
    def Li(i,j='1234'):return marker('D',i,j)
    @lru_cache(None)
    def lc(n,a,g):
        # n-th massless logarithmic moment, arguments ordered by size.
        if n==1:return (L(g)-L(a))/(S[g]-S[a])
        return (Q(1,n-1)-S[a]*lc(n-1,a,g))/(S[g]-S[a])
    @lru_cache(None)
    def massive(A,C):
        a,c=S[A],S[C]
        la,lc=-L(A),-L(C)
        assert D[A].degree()==D[C].degree()==0
        k=(1-a-c)**2-4*a*c
        F=marker('i3m')*(-1)
        z=-(a*(1-a+c)*F-(1-a-c)*lc-2*a*la)/k
        x=-(c*(1-c+a)*F-(1-c-a)*la-2*c*lc)/k
        u=-(2*c*(1+a-c)*z+a*(1+c-a)*x-a*c*F-c*lc+a+c-1)/(2*k)
        r=-(3*a*(1+c-a)*z+a*a*F-(1-c)*lc-2*a)/(2*k)
        y=(z*c+x*a)/2
        p=-(2*a*c*y-a*c/3-(a*a*(1+c-a)*la+c*c*(1+a-c)*lc)/6)/(4*k)
        return F,z,x,u,r,y,p
    @lru_cache(None)
    def box(i,j,C,n):
        A=name(i+j);B=name(j+C);a,b,c=S[A],S[B],S[C]
        if n=='ld0':return Li(B)-Li(C,B)+(2*L(B)-L(C))*L(A)/2
        F,z,x,u,r,y,p=massive(A,C)
        E=(1-b)*(b-c)-a*b
        w=1+c-a-2*c/b
        d1=-b/E*(box(i,j,C,'ld0')+w*F/2)
        if n=='ld1':return -d1-F
        d2=-b/(6*E)*(a*b*d1+w*y-a*L(A)/2-b*L(B)+c*L(C)/2)
        t=3*d2+y
        if n=='ld21':return -2*t/b-z
        if n=='ld22':return 2*(1-b)*t/b/a-b*lc(1,C,B)/a+z/a
        if n=='ld24':return 2*(c-b)*t/b/a-b*lc(1,B,'1234')/a+c*z/a
        d3=-b/(10*E)*(a*b*d2+w*p-a*a*L(A)/24-b*b*L(B)/12+c*c*L(C)/24+a*b/12)
        v=5*d3+p
        if n=='ld311':return -(12*v/(b*b)+(b+c)*r/b+a*u/b)
        if n=='ld314':return 12*(c-b)*v/b/b/a+c*c*r/b/a-(b-c)*u/b-b*lc(1,B,'1234')/2/a
        if n=='ld322':return -(12*(1-b)**2*v/b/b/a/a+(b+c-2*c*b)*r/b/a/a-b*lc(2,C,B)/2/a+b*(b-1)*lc(1,B,'1234')/2/a/a+(1-2*b)*u/b/a+(c*b+b*a-b)*lc(1,C,B)/2/a/a)
        assert n=='ld344'
        return -(12*(b-c)**2*v/b/b/a/a+c*(c-2*b)*u/b/a+c*c*(c-b)*r/b/a/a+b*(b-c)*lc(1,B,'1234')/2/a/a+b*lc(2,B,'1234')/2/a)
    @lru_cache(None)
    def line(n,*args):
        if n=='one':return Line(1)
        if n=='z2':return marker('z2')
        if n=='log':
            i,j=args
            return L(j)-L(i)
        if n in ('lc0','lc1','lc2','lc3'):
            i,j=args;k=int(n[-1])
            if len(i)==1:return lc(k,j,name(i+j))
            return massive(i,j)[(0,1,3,4)[k]]
        if n=='le1':
            i,j,k,l=args
            return (line('ld0',i,j,k)+box(l,k,name(i+j),'ld0')-line('ld0',j,k,l)-box(i,j,name(k+l),'ld0'))/(S[name(i+j+k)]*S[name(j+k+l)]-S[name(j+k)])
        i,j,k=args
        if len(j)==2:
            A=name(i+j);B=name(j+k)
            a,b,c=S[A],S[B],S[j]
            if n.startswith('lcd'):
                m=int(n[-1])
                if not m:return (L(A)+L(B)-L(j))/(a*b-c)
                return (a*lc(m,A,'1234')-c*lc(m,j,B))/(a*b-c)
            # Opposite box. Both triples are fixed in the direct chart.
            D['prod'+A+B]=D[A]*D[B]
            K=-Li(j,A)-Li(j,B)+Li(A)+Li(B)+Li(j,'prod'+A+B)+L(A)*L(B)
            if n=='ld0':return K
            M=K/(1+c-a-b)
            if n=='ld1':return M
            assert n=='ld21'
            return (-(b-c)*M+b*lc(1,B,'1234')-c*lc(1,j,A)-L(A))/(1+c-a-b)
        if len(k)==2:return box(i,j,k,n)
        A=name(i+j);B=name(j+k);C=name(i+j+k)
        a,b,c=S[A],S[B],S[C]
        t=c-a-b
        x=L(A)-L(C);y=L(B)-L(C)
        d0=Li(A,C)+Li(B,C)+x*y-marker('z2')
        if n=='ld0':return d0
        d1=-d0/t
        if n=='ld1':return -d1
        d2=-(a*b*d1-a*x-b*y)/6/t
        if n=='ld21':return -(6*d2+b*lc(1,B,C))/a
        d3=-(a*b*d2-a*a*x/12-b*b*y/12+a*b/12)/10/t
        if n=='ld311':return -(60*d3+b*b*lc(1,B,C)/2+a*b*lc(2,B,C)/2)/a/a
        assert n=='ld314'
        return -(60*d3+b*b*lc(1,B,C)/2+a*a*lc(1,A,C)/2)/a/b
    return line

ring=fmpq_mpoly_ctx.get(tuple('s'+k for k in letters))
uni=fmpq_mpoly_ctx.get(('X',))
def pack(tab):
    m={}
    for key,W in tab.items():
        offset=[min(0,min(a))for a in zip(*W)]
        terms=[{}for _ in range(6)]
        for e,w in W.items():
            h=tuple(i-j for i,j in zip(e,offset))
            for j,v in enumerate(w):
                if v:terms[j][h]=v
        m[key]=offset,[ring.from_dict(a)if a else None for a in terms]
    return m
@lru_cache(None)
def blocks():return pack(read())
def poly(P0):
    r=P()
    for (k,),v in P0.terms():r[int(k)]=v
    return r
def cooked(D,ch,db=None):
    if db is None:db=blocks()
    L=[D[k]for k in letters]
    V=[uni.from_dict({(j,):v for j,v in enumerate(t.coeffs())if v})for t in L]
    for label,(offset,num)in db.items():
        for t,seq in orbit(label).items():
            if chart(t)!=ch:continue
            p=seq[0]
            A=[V[p.index(i)]for i in range(11)]
            den=prod((f**(-offset[i])for i,f in enumerate(A)if offset[i]),start=uni.constant(1))
            yield t,[poly(u.compose(*A))if u else P() for u in num],poly(den)

class Average(Integrator):
    def __init__(self,D,mu,rr,ch):
        other=name(set('1234')-set(ch))
        lab={'s12':D[ch],'s34':D[other]}
        lab.update(D)
        super().__init__(lab,mu,rr)

def rational(D,ch,weight=one,db=None):
    F=formula(D)
    table=[defaultdict(Line)for _ in range(6)]
    for t,nums,den in cooked(D,ch,db):
        f=F(*t)
        for i,x in enumerate(nums):
            if not x:continue
            for k,(a,b)in f.v.items():
                r=weight*x*a;u=den*b
                g=r.gcd(u)
                table[i][k]+=Line(r//g,u//g)
    return table
def collect(D,ch,weight=one,db=None):
    table=rational(D,ch,weight,db)
    T=defaultdict(lambda:[Q(0)]*6)
    for col,row in enumerate(table):
        for k,h in row.items():
            if h.v:
                p,q=h.v[const]
                for pole,n,c in split(p,q):
                    T[k,pole,n][col]+=c
    return {k:v for k,v in T.items()if any(v)}
def setup(ch,z,t,w,y):
    pair={'12':'12','13':'13','14':'13'}[ch]
    r,mu,rr,weight,scale=point_chart(pair,z,t,w,y)
    if ch!='12':
        # The reference chart has the constant pairs 12 and 34 and measures 13.
        pp='1324'if ch=='13'else '1423'
        r={'s'+name(pp[int(i)-1]+pp[int(j)-1]):r['s'+i+j]for i,j in pairs}
    D=invariants(r)
    return D,mu,rr,weight,scale
def projected(ch,z,t,w,y,dps=70,weighted=True,db=None):
    ctx.dps=dps
    D,mu,rr,weight,scale=setup(ch,z,t,w,y)
    T=collect(D,ch,weight if weighted else one,db)
    ctx.cap=max((n+3 for k,p,n in T),default=4)
    A=Average(D,mu,rr,ch)
    values=[R(0)]*6
    for (k,p,n),row in T.items():
        v=A.moment(k,p,n)
        assert v.is_finite(),(k,p,n)
        for i,c in enumerate(row):
            if c:values[i]+=v*c
    if weighted:values=[v/R(scale).sqrt()for v in values]
    return values,len(T),ctx.cap

def hard(s,dps=60,db=None):
    ctx.dps=dps
    D=invariants({'s'+k:P([rat(v)])for k,v in zip(pairs,s)})
    assert D['1234']==one
    values=[R(0)]*6
    for ch in ('12','13','14'):
        F=formula(D)
        C=list(cooked(D,ch,db))
        lines=[F(*t)for t,n,d in C]
        A=Average(D,0,1,ch)
        ctx.cap=4
        for (t,nums,den),line in zip(C,lines):
            v=sum((A.moment(k,None,0)*a[0]/b[0]for k,(a,b)in line.v.items()),R(0))
            assert v.is_finite(),(ch,t)
            for i,a in enumerate(nums):values[i]+=v*a[0]/den[0]
    return values
if __name__=='__main__':
    from v20virt_check import run,mp
    mp.dps=55
    v=['.14','.19','.18','.21','.12','.16']
    print('build',time.monotonic(),flush=True)
    y=hard(v)
    x=run([list(map(mp.mpf,v))])[0]
    print('exact',y,'ref',x,flush=True)
    print('diff',[float(u)-float(w)for u,w in zip(y,x)],flush=True)
    for ch in ('12','13','14'):
        tic=time.monotonic()
        t=projected(ch,'.37','.61','.29','.49')
        print(ch,t,round(time.monotonic()-tic,3),flush=True)

