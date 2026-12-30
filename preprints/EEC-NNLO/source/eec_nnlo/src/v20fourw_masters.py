"""Marked angular scalar masters through b^2, with a common factor b.
Real logs and real dilogs only. Same formulas evaluated in the t-GPL ring."""
from v20four_sphere import R,Jet,ctx,Angular,events
from functools import lru_cache
from math import prod
def dil(x):
    if R(x).overlaps(1):return R(2).zeta()
    if x>1:return 2*R(2).zeta()-x.log()**2/2-(1/x).polylog(2)
    return x.polylog(2)
class Marks:
    def __init__(self,x,y,g,T,S,B,log,Li2,red=lambda x:x,eq=lambda a,b:a==b,one=R(1)):
        # T,S are the two roots of r^2-(x+y)r+g=0 with T>S.
        self.red=red;self.eq=eq;self.log=log;self.Li2=Li2;self.one=one
        self.B=B;self.h2=one/2
        self.A=red(x-g);self.V=red(y-g);self.g=g;self.m=red(1-x-y+g)
        self.Z=red(g*self.m/(self.A*self.V))
        A,V=self.A,self.V;Z=self.Z
        self.zeta=Li2(one)
        self.T=T;self.S=S
        self.roots=[None,0*one,one,red(-g/A),red(-y/A),red(x/A),red(1+y/A)]
        self.C0=red(g+V*Z)
        self.E=red(x+V*(1-Z))
    def null(self,i,h):
        # 1/v or 1/(V-v) times 1/(x-a), x=u/A. h=0 means numerator 1.
        log=self.log;Li=self.Li2;B=self.B;red=self.red
        l=self.Z if i==6 else red(1-self.Z)
        a=self.roots[h]
        L=log(l)
        C=red(1/(self.V*l)) if h==1 else 0
        U=red(1/self.V if h==0 else 1/(self.V*(l-a)))
        W=-self.zeta-Li(red(1-1/l))
        if h==1:W+=L*L
        if h>=2:W+=2*(L*log(red(1-l/a))+Li(red(l/a)))-Li(red(1/a))
        return -C*(1+2*B+B**2*self.zeta)*self.h2 + U*(B*L+B**2*(2*L+self.h2*L*L+W))
    def massive(self,i):
        red=self.red;eq=self.eq;log=self.log;Li=self.Li2;B=self.B
        C,E=(self.C0,self.E)if i==7 else(self.E,self.C0)
        beta=red(1-self.g/(E*C))
        p=red((self.T-C)/E)
        q=red((self.S-C)/E)
        def part(l,c):
            if eq(l,0)or eq(c,0):return 0
            if eq(l,1):return -Li(red(-c/(1-c)))
            if eq(l,c):return self.h2*log(red(1-c))**2
            return (-log(red(1-c))*log(red(c/(l-c)))+
                Li(red(l/(l-c)))-Li(red(l*(1-c)/(l-c))))
        def D(l):
            return -Li(l)+part(l,beta)-part(l,p)-part(l,q)
        ans={}
        ans[0]=B**2*(D(p)-D(q))/(self.T-self.S)
        ans[1]=(-(1+2*B+B**2*self.zeta)*self.h2+B**2*(
            self.h2*log(red(C/E))**2-Li(beta)+Li(p)+Li(q)+D(beta)))/C
        for h in ((2,3,4)if i==7 else(2,5,6)):
            a=self.roots[h]
            c=red(C+a*(E-C))
            if h==2:d=E
            elif h in (3,6):d=red(self.V*(a-self.Z))
            else:d=red(self.V*(a-(1-self.Z)))
            s=red((c+d)/(2*a*E))
            t=red((c-d)/(2*a*E))
            ans[h]=-B**2*(D(s)-D(t))/d
        return ans
    def all(self,raw):
        # raw contains b*unmarked averages B0,...,B7. B0=1, only
        # the rational coefficient of B0 includes its b normalization.
        A=self.A;V=self.V;B=self.B
        out={'N':1-B+(3-self.zeta)*B**2}
        mass={i:self.massive(i)for i in (7,11)}
        for i in (6,10,7,11):
            a=([ (1+2*B)/V, A*raw[1], -A*raw[2] ]if i==6 else
               [ (1+2*B)/V, A*raw[2], -A*raw[1] ]if i==10 else
               [raw[7], A*raw[3], -A*raw[5]]if i==7 else
               [raw[7], A*raw[5], -A*raw[3]])
            for h in range(3):
                out[f'I{i}_{h}']=a[h]+(mass[i][h]if i in mass else self.null(i,h))
        for i,j,h,sign in ((6,7,3,1),(10,7,4,-1),(10,11,5,1),(6,11,6,-1)):
            base=raw[4 if (i==6)==(j==7)else 6]
            out[f'P{i}_{j}']=base+(self.null(i,h)-sign*mass[j][h])/(A if j==7 else -A)
        return out

def num(z,k,t):
    X,Y,g,A,V,m,J=events(z,k,t)
    s=Angular(g,A,V)
    raw=[Jet([1]),s.pair(5,1,6,1),s.pair(5,1,10,1),s.pair(5,1,7,1),s.pair(6,1,7,1),
        s.pair(9,1,7,1),s.pair(10,1,7,1),s.single(7,1)]
    # Evaluate equal arguments exactly when rounding leaves overlapping balls.
    M=Marks(X,Y,g,t,g/t,Jet([0,1]),lambda x:abs(x).log(),dil,eq=lambda a,b:R(a).overlaps(R(b)))
    return M.all(raw),{f'B{i}':v for i,v in enumerate(raw)}
if __name__=='__main__':
    ctx.cap=3;ctx.dps=70
    U,H=num(R(1)/2,R(1)/3,R(2)/3)
    print([[n,*[float(k[j])for j in range(3)]]for n,k in U.items()])
