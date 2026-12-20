"""A complementary angular reduction without radial source derivatives.
Split D12=D02+(D12-D02), D03=D13+(D03-D13). The surviving cycle
then has only linear forms in each unobserved momentum.
"""
from v20jfull_face import *
def lower(data):
    out=defaultdict(lambda:defaultdict(Q))
    for n,X,D,q,i in data:
        H,R=D[1],D[2]
        for a in range(R+1):
            for b in range(H+1):
                if not a+b:continue
                V=(a-1,H-b,R-a,b-1,-1)
                p=tuple(j for j,u in enumerate(V)if u<0)
                out[p][n,X,V]+=q*comb(H,b)*comb(R,a)*(-1)**(a+b+1)
    return {p:[(n,X,D,q,i)for(n,X,D),q in L.items()if q]for p,L in out.items()}
class Linear(Square):
    def expression(self,data):
        C=defaultdict(Rat)
        fr=self.r-self.A0-self.A1;fs=self.z-self.B0-self.B1
        tilt=self.eta-self.xi
        mu=[self.A0-self.A1-tilt*fr,self.B1-self.B0+tilt*fs]
        cov=[[self.AA+fr**2,-self.AB-fr*fs],[-self.AB-fr*fs,self.BB+fs**2]]
        M={}
        for n,X,D,z,i in data:
            H,R=D[1],D[2]
            assert D[0]==D[3]==D[4]==-1 and R+H<=2
            d=self.n-R-H
            a=X[2]+2-R;b=X[3]+2-H
            assert min(a,b)>=0
            G=Rat([0]*n+[z])*Rat(gamma(d+3).coeffs())
            if D not in M:
                p=Rat([1+d,-2])
                V=mu[0]**R*mu[1]**H*self.Det**(-1-self.n)*rise(p,R+H)
                if R+H==2:
                    i0,j0=[0]*R+[1]*H
                    V=V+cov[i0][j0]*self.Det**(-self.n)*(2*p)
                M[D]=V
            V=self.x**(X[0]+2)*self.y**(X[1]+2)*self.r**a*self.z**b*self.H**(-X[3]-2)
            V=V*M[D]*self.S**(-4-self.n)
            for W in self.W:V=V/W
            for exp,q in V.D.items():C[exp]+=q*G
        return (Expr(C)*self.jac).D
from v20star import rise
if __name__=='__main__':
    ctx.cap=15
    for JJ in [(12,13),(12,)]:
        k=((15,),(1,2,4),JJ)
        I,J,U=subtables(k,cases(0)[k])[0]
        print(JJ,len(U),flush=True)
        for p,L in lower(U).items():
            try:
                print(p,len(L),[(len(E),o)for D,E,o in treeparts((I,p,J),0,L)[1]],flush=True)
            except Exception as e:print(p,type(e).__name__,str(e)[:90])
        S=Linear(I,J,0);D,E=S.get(U)
        print('linear',len(E),S.orders(D)[:1],flush=True)
        audit(D,E,list(S.active))
