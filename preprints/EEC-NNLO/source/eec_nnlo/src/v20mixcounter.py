"""Complete 4D counterterms for the no-exchange FFA five-leg cut.

Arrays for the cut have powers -4..0. Arrays for GA,GF have -2..2.
The unintegrated q->qij term is a separate input (v20mixtri).
"""
from v20pure import read,moment,cauchy,mul,tree,mp,np,ROOT
from v20mixsoft import three,hpl
from functools import lru_cache
import json
from scipy.special import roots_legendre

def proj(z,b):
    f=mp.mpf('.5')
    def g(x):return mp.exp(mp.euler*x*b)*mp.gamma(1+x*b)
    def q(i,j):return moment(b,i,j)
    def mu(i,j):return q(i,j)-2*g(j)/j if j else -3*b/2
    gg=b*(mp.beta(2*b,2*b)-2*mp.beta(1+2*b,1+2*b)+mp.beta(2+2*b,2+2*b))
    dq=q(0,2)-g(2)
    dg=gg-g(2)
    A=4*g(f)*g(1+f)/3
    B=g(2)*g(-1-f)*g(1)*g(f)/(6*g(1+f)*g(-1)*g(-f))
    e=mu(0,2+f)-mu(f,2)
    joint=2*g(f)*A/g(2)*(mu(-f,2)-mu(0,1+f))+B*(mu(-2,2)-2*mu(0,0))+A*mu(-f,f)/2
    pair=g(2)*mu(-1,1)+8*g(f)*e/3
    # J cancels O_corr vs 2*(S-O) exactly through the constant term.
    z2,z3,z4=map(mp.zeta,(2,3,4))
    joint+=b**4*(-6*z4+3*z3-z2/2)/4
    L,L1,Lx,L2=[tree(z,b,k)for k in (0,1,1+f,2)]
    return [L,L1,L2,-2*g(1)**2,-2*dq,-2*dg,
            4*dg*g(1)**2*L1,16*g(f)*g(1+f)*e*Lx/3,
            2*dq*dg*L,2*(q(-1,1)*gg+joint-pair-2*g(1)*gg)*L,
            2*L/g(2),A*(q(1+f,2)-q(0,2))]
@lru_cache(None)
def projection(z):
    return cauchy(lambda b:proj(mp.mpf(str(z)),b))
def li31(s):
    if s<=1:return hpl(s)[2]
    t=mp.log(s)
    u,v,w=hpl(1/s)
    return w+t**4/24-t*u-2*v-7*mp.zeta(4)/4+t*mp.zeta(3)
def shift(R):
    """int p_q(x) [Li3(-R/x)-Li3(-R)] dx."""
    R=mp.mpf(R);u=-1/R;t=mp.log(R)
    l1=-mp.log(1-u);l2=mp.polylog(2,u);l3=mp.polylog(3,u);l4=mp.polylog(4,u)
    def I(m):
        s=l1-mp.fsum(u**j/j for j in range(1,m+1))
        return l3/m-l2/m**2+(l1-s/u**m)/m**3
    def X(m):return (-1)**m*mp.factorial(m)*(2*mp.zeta(m+1)-1-mp.power(2,-1-m))
    poly=((3*t*t+mp.pi**2)*X(1)-3*t*X(2)+X(3))/6
    return poly-2*(li31(-u)+l4)+3*l3/2-I(1)-I(2)

def shiftlogs(H,A,B):
    def ex(l):return [l**j/mp.factorial(j)for j in range(5)]
    h,a,b=map(mp.log,(H,A,B))
    v=ex(2*a+(b-h)/2);w=ex(2*b+(a-h)/2)
    u=ex((3*a+b)/2);q=ex((3*b+a)/2)
    return [l+r-x-y for l,r,x,y in zip(v,w,u,q)]
def shiftpoly(H,A,B):
    return (shift(A/H)+shift(B/H))/2-shift(A/B)-shift(B/A)
def Kmom(H,A,B):
    v=three(H,A,B)
    h=mp.log(H)
    w=[mp.fsum(v[j]*h**(k-j)/mp.factorial(k-j)for j in range(k+1))for k in range(5)]
    return [v,w,shiftlogs(H,A,B),[0,0,0,0,shiftpoly(H,A,B)]]
def Lint(z,n=26,dps=42):
    x,w=roots_legendre(n)
    with mp.workdps(dps):
        z=mp.mpf(str(z))
        out=np.full((4,5),mp.zero,dtype=object)
        for u,v in zip(x,w):
            r=(mp.mpf(u)+1)/2
            jac=mp.mpf(v)*2*r**7
            for t,q in [(r**8/2,1-r**8/2),(1-r**8/2,r**8/2)]:
                D=1-z*t
                p,q1,q2=z*t*q/D,(1-z)*t/D,q
                bar=jac*t*t*q*q/(2*D**3)
                for H,A,B in ((p,q1,q2),(q1,q2,p),(q2,p,q1)):
                    out+=bar*(2*H+A*A+B*B)/(A*B)*np.array(Kmom(H,A,B),dtype=object)
    return np.asarray(out,float)
@lru_cache(None)
def DO():
    import sympy as s
    return [np.array([float(s.sympify(q,locals={'J':s.S.Zero})) for q in read('v20mix'+name)[name]])for name in 'DO']

def insertion(z,GA,GF,Sg,tri=None,n=26):
    GA0,GA1=np.asarray(GA,float)
    GF0=np.asarray(GF,float)
    if GF0.ndim==2: GF0=GF0[0]
    Sg=np.asarray(Sg,float)
    L,L1,L2,S,Q,P,C,E,dis,K,Z,X=projection(z)
    D,O=DO()
    c,h,p,r=Lint(z,n)
    out=dict(negS_gamma=mul(S,GA1),negS_g=-Sg,OD_independent=-mul(S,h),
             OD_corr_noJ=mul(L2,O-D),negPair_q=mul(Q,GA0),negPair_g=mul(P,GF0),
             negPair_K=-mul(Q,c)+mul(X,p)+r,negPair_gluon=C,negPair_quark=E,
             disjoint=dis,tri_overlap_noJ=K+mul(Z,D))
    if tri is not None:out['negTriR']=-2*mul(L,np.asarray(tri,float))
    out['sum']=np.sum(list(out.values()),axis=0)
    check=dict(GA=[GA0[:2]-[L[0],L[1]+L[1]-11*L[0]/6],
                   GA1[:2]-[L[0],L[1]+L1[1]-11*L[0]/6]],
               Sg=Sg[:2]-[1.5*L[0],2.5*L[1]+L1[1]-4.5*L[0]],
               K0=c[:2]-[L[0],2*L[1]])
    return {k:v.tolist()for k,v in out.items()},{k:np.array(v).tolist()for k,v in check.items()}
def stored(n=26,tri=None):
    GA=read('v20mixfour_0.5_24')['series']
    GF=read('v20purefour')['points']['0.5']['estimates'][-1]['series']
    Sg=read('v20mixinsert_full_0.5_23')['series']
    out,check=insertion(.5,GA,GF,Sg,tri,n)
    return dict(n=n,terms=out,check=check,tri=tri)
if __name__=='__main__':
    out=stored()
    print(out,flush=True)
    (ROOT/'results/v20mixcounter.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
