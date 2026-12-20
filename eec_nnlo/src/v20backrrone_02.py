"""One endpoint and a disjoint spectator pair. Dual gap finite parts and the mirror terms."""
from v20rfseven_guard import install
if __name__=='__main__':install(870)
from v20backrrone_gamma import *
from v20backrad_ib import reduce

def prepare():
    T=defaultdict(lambda:P([]))
    for k in (2,3):
        for col,rt,h,p0 in read((0,2),k):
            z,x,y,l,t,j,u,v,p,c,a,q=h
            for d,w in spin(z,x,y,l,t,j,u,v,p,q,c,a):T[k,col,*d]+=jet(p0*w)
    U={key:jet(p)for key,p in T.items()if jet(p)}
    print('02',len(U),flush=True)
    return U

@cache
def monomial(k,j):
    return (-1)**j*comb(-k+j-1,j)if k<0 else comb(k,j)

@cache
def residue(x,y,v,q,c,a):
    """Coefficient of r^0 at r=0 for X^x Y^y r^v (1+r)^q C^c A^a, with (t2+t3)^2=1."""
    D=Counter()
    if v>0:return D
    R=Ctx.get(('X','Y','r'));X,Y,r=R.gens()
    M=(R.constant(1),r*X,r*(X+Y-1)+r**2*X)
    def rec(j,h,u):
        if h> -v:return
        if j==3:
            for (i,k,l),z in u.terms():
                if l==-v:D[x+int(i),y+int(k)+a+c-h1[0]-h1[1]]+=z
            return
        for n in range(-v+1-h):
            w=monomial((q,a,c)[j],n)
            if not w:continue
            if j:h1[j-1]=n
            rec(j+1,h+n,u*w*((r if not j else M[j])**n))
    h1=[0,0]
    rec(0,0,R.constant(1))
    return {d:num for d,num in D.items()if num}

@cache
def internal(x,y,v,q,c,a):
    T=ZERO
    for tag,z in reduce(x,y,v,q,a,c).items():
        T+=z*high.inner(*tag,False)[0]
    M=ZERO
    for (i,j),num in residue(x,y,v,q,c,a).items():
        M+=num*at(bubble(i,j,1,-1),1)
    # At infinity use r'=1/r and swap X,Y. The pole and the logarithm both change sign.
    for (j,i),num in residue(y,x,-v-q-a-2*c,q,c,a).items():
        M+=num*at(bubble(j,i,1,-1),1)
    return jet(T),jet(T+M)

@cache
def external(z,m,u,p):
    B=beta(u,p)
    A=outer(z,m,-1,0)
    return jet(at(B,0)*at(A,0)),jet(at(B,0)*at(A,0)+at(B,-1)*at(A,1))

def evaluate(T):
    internal.cache_clear();external.cache_clear()
    S=defaultdict(lambda:P([]))
    for (k,col,z,m,x,y,u,v,p,q,c,a),num in T.items():
        ext=external(z,m,u,p)
        if not any(ext):continue
        inn=internal(x,y,v,q,c,a)
        S[k,col]+=jet(num*(ext[0]*inn[0]+ext[1]*inn[1])/2)
    return S
if __name__=='__main__':
    expand('02',evaluate,prepare())
