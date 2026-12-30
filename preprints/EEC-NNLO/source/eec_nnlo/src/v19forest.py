"""Local exponential soft forest in physical projective coordinates, all permutations."""
from v18physical import *
import v11col
cols=('FFF','FFA','FAA','FFf','FAf','S')
T=np.longdouble
gamma=np.exp(-T('.57721566490153286060651209'))
def measure(s,I,test):
    m=sum(s[i,j]for i,j in combinations(I,2))
    x={i:sum(s[i,j]for j in I)/m for i in I}
    return m,sum(x[i]*x[j]*test(s[i,j]/(m*x[i]*x[j]))/2 for i,j in combinations(I,2))
@lru_cache(None)
def four():
    rows=v11col.read()
    P=np.array([[v11col.pairs.index(tuple(sorted((p[i],p[j]))))for i,j in v11col.pairs]for p in permutations(range(4))])
    R=[]
    for k,r in rows.items():
        for E,p in r.items():
            for m,v in p.terms():
                R.append((k,E,list(map(int,m)),T(int(v.numerator))/int(v.denominator)))
    num=np.array([m for k,E,m,w in R])
    den=np.array([list(e)+[0]*(4-len(e))for k,e,m,w in R])
    A=np.array([[int(mask>>i&mask>>j&1)for i,j in v11col.pairs]for mask in range(16)])
    Z=np.zeros((6,6,len(rows)),dtype=T)
    for j in range(6):
        for src in ('RRg','RRi','RRq','RRs'):
            for c,L in v11col.operator(src,j).items():
                for k,w in L.items():Z[j,cols.index(c),list(rows).index(k)]+=T(int(w.numerator))/int(w.denominator)
    return P,num,den,A,Z,np.array([[w if k==l else 0 for k,e,m,w in R]for l in rows])
def insert(s,I,b):
    P,num,den,A,Z,F=four()
    X=np.array([s[i,j]for i,j in combinations(I,2)])[P]
    U=X@A.T;U[:,0]=1
    y=np.column_stack([X,np.full(len(P),-b)])
    W=np.prod(y[:,None,:]**num,axis=-1)/np.prod(U[:,den],axis=-1)
    C=((W@F.T)@Z.reshape(36,-1).T).reshape(24,6,6)
    return np.take_along_axis(C,P.argsort(axis=1)[:,:,None],axis=1).mean(0)
def dip(s,i,j,a):return s[i,j]/(s[i,a]*s[j,a])
def cut(s,i,j,a):return np.exp(-gamma*(s[i,a]+s[j,a])/s[i,j])
def eval5(s,b,test=lambda z:6*z*(1-z)):
    h=1+b
    V=range(5)
    assert abs(sum(s[i,j]for i,j in edges)-1)<1.e-10
    mat=trace([s[i,j]for i,j in edges],h)
    R=measure(s,V,test)[1]*np.array([mat[c]for c in cols])
    S=np.zeros(6,dtype=T);D=S.copy();O=S.copy()
    for a in V:
        I=[i for i in V if i!=a];H,W=measure(s,I,test)
        Y=insert(s,I,b)
        S+=W/5*H**(2-5*h)*sum(dip(s,i,j,a)*cut(s,i,j,a)*y for (i,j),y in zip(combinations(I,2),Y))
    for a,l in edges:
        I=[i for i in V if i not in (a,l)]
        H,W=measure(s,I,test)
        for g in I:
            i,j=[u for u in I if u!=g];u=s[i,g];v=s[j,g]
            TG=h*(2*s[i,j]*H+h*(u*u+v*v)+2*b*u*v)/(u*v)
            fac=W*H**(2-5*h)*TG/60
            A=np.zeros(2,dtype=T);B=A.copy()
            for m,n in combinations(I,2):
                c=np.array([0,1]if g in (m,n)else [2,-1])
                x,y=s[m,a],s[n,a];r,t=s[m,l],s[n,l]
                d=s[m,n];w=s[a,l]
                E=d/(x*y);F=d/(r*t)
                U=x+r;V0=y+t;X=x/U;Y=y/V0
                ls=d/w*(1/(x*t)+1/(y*r))-E*F
                K=d/(w*U*V0);P=((X-Y)/w)**2
                L=(1-(X+Y-2*X*Y)/2)*ls+h*P-2*K
                f=cut(s,m,n,a);k=cut(s,m,n,l)
                A+=c*E*f;B+=c*F*k
                D[1:3]+=fac*c*L*f*k
                D[3:5]+=2*fac*c*(K-P)*f*k
                for p,q,base,other in [(a,l,E*f,k),(l,a,F*k,f)]:
                    O[1:3]+=fac*c*base*(sum(dip(s,o,p,q)*cut(s,o,p,q)for o in (m,n))-dip(s,m,n,q)*other)
            ind=fac*np.convolve(A,B)
            D[:3]+=ind;O[:3]+=2*ind
    return np.array([R,S,D,O,R-S-D+O])
def point(energy,angle):
    Y=np.array([[1,0,0,0],[-1,0,0,0],[.3,.6,-.2,.4],[-.3,.1,.8,.1],[.4,.6,.05,-.2]],dtype=T)
    for j,(i,t) in angle.items():Y[j]=Y[i]+np.sqrt(T(t))*Y[j]
    Y/=np.sqrt(np.sum(Y**2,axis=1))[:,None]
    a=np.array([energy.get(i,1)for i in range(5)],dtype=T)
    s=np.sum((Y[:,None,:]-Y[None,:,:])**2,axis=-1)*a[:,None]*a
    return 2*s/s.sum()
def run():
    cases={'soft':lambda u:({4:u},{}),'double':lambda u:({3:u,4:2*u},{}),'mixed':lambda u:({4:u},{3:(0,u)}),'triple':lambda u:({3:u,4:u},{3:(0,u),4:(0,u)}),'ordered':lambda u:({3:u,4:u*u},{3:(0,u),4:(1,u)}),'wall':lambda u:({4:u},{3:(0,u*u)})}
    rows=[]
    for b in [T(0),T('.137')]:
        for name,draw in cases.items():
            for i in (2,3,4):
                s=point(*draw(T(10)**(-i)))
                r=eval5(s,b)
                change=max(abs(r[-1]))/max(abs(r[0]))
                print(float(b),name,i,float(change),flush=True)
                rows.append(dict(b=float(b),case=name,power=i,relative=float(change),values=r.astype(float).tolist()))
    (root/'results/v19forest.json').write_text(json.dumps(dict(colors=cols,terms=['R','S','D','O','remainder'],rows=rows),indent=1)+'\n')
if __name__=='__main__':run()
