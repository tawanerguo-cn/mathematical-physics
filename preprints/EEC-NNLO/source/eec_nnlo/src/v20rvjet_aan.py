"""Additional angular systems needed by the C_F C_A n_f channel."""
from v20rvjet_exact import *
from v20rvjet_cont import raise_p
from v20rvjet_ibp import Euler
from v20rvjet_period import spin_initial
from v20rvjet_scalar import rows,lower
from collections import Counter
from flint import fmpq_poly as Poly

@lru_cache(None)
def special(slope,exp):
    a,p,q=slope
    assert slope==(-3,0,3)
    z=s.Rational(q,a)
    A=s.Matrix([[0,a,0],[0,-1,0],[-1-p,0,a+1+p]])
    B0=s.Matrix([[p,0,-p],[z*(-a+p),a+1+q,-p*z],[1+p,0,-1-p]])
    x,y,m,n,d=exp
    I=s.eye(3)
    U=I*m+A,I*n+B0,I*d
    F=s.diag(I*x,I*x-U[0]-U[1]),s.diag(I*y,I*y+U[1]+U[2])
    l=1+a+p
    g=reg(gamma(((1,l),(1,1+q)),((1,l+q+1),))[1])
    h=reg(gamma(((1,1),(1,a+1),(1,1+p),(1,-l)),((1,-a),(1,-p),(1,l+1)))[1])
    init=[s.Matrix([v,0,((1+p)*v+a*w)/l])for v,w in zip(g,h)]
    return U,push(U,F),init
class Extended(Euler):
    def __init__(self,U,T):
        self.dim=U[0].rows
        self.U=U
        self.M=[tuple(map(mat,U)),tuple(map(mat,T))]
        self.alternative=False
        self.mapping=(-U[2].inv()*U[0].row_join(U[1])).tolist()
def newfinish(table,provider,verbose=True):
    out=defaultdict(lambda:s.S.Zero)
    for key,terms in table.items():
        if not terms:continue
        U,T,init=provider(*key)
        E=Extended(U,T)
        reduced=E.process(terms)
        if verbose:print('new IBP',key,len(terms),len(reduced),min((w.val()for w in reduced.values()),default=0),flush=True)
        if not reduced:continue
        C=moments(U[0],U[1],init)
        K=moments(*T,C)
        for (a,g),v in reduced.items():
            w=v.series(3)
            if not w:continue
            assert min(w)>=3-N,(key,a,g,w)
            for m in range(0,4-min(w)):
                t=sum(reg(g)[i]*K[m-i][a]for i in range(m+1))
                for n,c in w.items():
                    if n+m<=3:out[n+m-2]+=t*c
    return {j:s.expand(v)for j,v in sorted(out.items())}

@lru_cache(None)
def angm(i,j,k):
    # a=-3b, p=0, q=3b, Z basis. i=-1,0, j=-1.
    a=-3*b;p=R(0);q=3*b;K=1+2*b
    Y,S,Z=base(0),base(1),base(2)
    assert j==-1 and i in (-1,0,1)
    denom=K
    if i==1:
        d=a+2*b+1
        J=d*(K+1)
        y=mix(shift(Y,c=d*(a+b+1)),shift(Y,U,q*d),shift(S,V,a*d))
        z=mix(shift(Y,c=b*d),shift(Y,U,2*q*b),shift(S,V,2*a*b),shift(Z,U,a*a+2*a*b+a*q+2*a+2*b+q+1))
        w=mix(shift(Y,U,q*d),shift(S,V,a*d))
        Y,S,Z=(shift(v,c=1/J)for v in (y,w,z))
        a+=1;K+=1
    if i==-1:
        aux=mix(shift(S,c=-a*b),shift(Y,c=-b*(a+2*b)),shift(Z,c=(a+b)*(a+2*b)))
        first=shift(aux,times(U,-1),K/(a*b*(a+b)))
    else:first=shift(Z,c=K/b)
    H=mix(Y,shift(S,c=-1))
    ans=first
    for d in range(k):
        up=mix(shift(Y,c=a+b+p+1),shift(S,c=-a),shift(H,U,-a))
        us=mix(shift(S,c=a+2*b+p+1),shift(H,U,-q))
        uh=mix(shift(Y,c=a+b),shift(S,c=-2*(a+b)),shift(H,U,1-a+p+q))
        op=shift(H,c=(K+d)/(a+b))if i==-1 else Y
        ans=mix(ans,shift(op,c=sign(d+1)*comb(k,d+1)))
        Y,S,H=[shift(z,c=1/(K+d+1))for z in (up,us,uh)]
        p+=1
    return shift(ans,c=1/denom)

def alpha_rational(core,X,Z,A,nu,eta,m):
    i=1+nu[0]-A-(sum(eta)+len(eta))
    j=1+nu[-1]-A
    z=1+nu[1]if len(nu)==3 else 0
    arg=((A,-1),(i,1),(j,1))
    if z:arg=arg+((z,0),)
    return gamma(arg,((i+j+z,2),))

def attach3(T,Xtra,key,m,val,gg):
    core,k,X,Z,A,nu,eta=key
    if k==0:
        p,q,r=core;p-=A
        x,y,z=X
        for det in range(3):
            v=3*int(det==1);w=3*int(det==2)
            if (q>=0 and not v) or (r>=0 and not w):continue
            F,H=gamma(((1,1),(1+q,1-v),(1+r,1-w),(-q-r-1,v+w-1)),((-q,v),(-r,w),(2+q+r,2-v-w)))
            X1=2+x+p+q+int(det!=2)
            Y1=2+y+p+r+int(det!=1)
            R1=2+z+q+r+int(det!=0)
            assert Z[0]==0
            ex=(X1+R1-1-Z[1],Y1-1,R1-1,X1-1,-Z[2])
            put(T['plain',None,(5,3,2,3,0)],(ex,0,combine(gg,H)),F*val)
        return
    p,q,r,a,bb,c,x,y,z,w=sample(key,m)
    for det in range(3):
        j=int(det!=0)
        A0=2+x+y-w+2-j+p
        B0=2+z+j+q+r
        M=z+j
        ex=(B0-1,A0-1,0,M,-5)
        if not j:
            if min(q,r)>=0 and not bb+c:
                for (l0,m0,G),v in aligned(q,r,x,y).items():
                    put(T['plain',None,(2,5+a,1,1,-8)],(add(ex,(0,0,l0,m0,0)),0,combine(gg,G)),val*v)
                continue
            if r>=0 and not c:terms=(q,bb,r,x+1,3,y+1,3)
            else:terms=(r,c,q,y+1,3,x+1,3)
        else:
            xx,yy,qq,rr,jj,kk=(x,y,q,r,bb,c)if det==1 else(y,x,r,q,c,bb)
            if yy>=0:terms=(xx+1,3,yy,qq,jj-3,rr,kk)
            else:terms=(qq,jj-3,rr,xx+1,3,yy,0)
        i,ii,t,S,ss,v,vv=terms
        slope=(ii,vv,ss)
        param=(2+bb+c,5+a,1,1+3*j,-8)
        for z0 in range(t+1):
            if ii==-3:
                ang=angm(i+z0,v,S)
                out=Xtra[slope,param]
            elif ii==0 and i+z0>=0:
                # Expand the remaining nonnegative integral power directly.
                for (l0,m0,G),v0 in aligned(i+z0,0,S-1,v-1).items():
                    put(T['plain',None,param],(add(ex,(0,0,l0,m0,0)),0,combine(gg,G)),val*v0*sign(z0)*comb(t,z0))
                continue
            else:
                ang=three(slope,i+z0,v,S)
                out=T['plain',slope,param]
            for (du,l),op in ang.items():
                put(out,(add(ex,du),l,gg),val*op*sign(z0)*comb(t,z0))

@lru_cache(None)
def bank():
    out={}
    for c,E,M,P in rows():
        if c!='FAf':continue
        T=defaultdict(Poly)
        for key,j,w in lower(E,M,P):T[key]+=Poly([0]*j+[w])
        out[E,M]=[(key,w)for key,w in T.items() if w]
    return out
def scalar(y):return sum(c*(4+2*b)**i for i,c in enumerate(y.coeffs()))
def merge(*series):
    return {k:s.expand(sum(w.get(k,0)for w in series))for k in range(-6,2)}
def plain(choose):
    T=defaultdict(dict);extra=defaultdict(dict)
    n,Gn=norm()
    for (E,M),terms in bank().items():
        if M not in ((0,3),(0,1,3),(0,3,11))or not choose(E,M):continue
        for key,y in terms:
            core,k,X,Z,A,nu,eta=key
            g,G=alpha_rational(core,X,Z,A,nu,eta,M)
            if M==(0,3,11):
                Z=(*Z[:2],Z[2]+1+sum(eta));assert len(eta)==1
            key=(core,k,X,Z,A,nu,eta)
            attach3(T,extra,key,(0,3),scalar(y)*n*g,combine(G,Gn))
    return merge(finish(T,True),newfinish(extra,special))
def rot(choose):
    T=defaultdict(dict);n,Gn=norm()
    for (E,M),terms in bank().items():
        if M not in ((0,1,7),(0,3,7))or not choose(E,M):continue
        for (core,k,X,Z,A,nu,eta),y in terms:
            if M==(0,1,7):core=core[::-1];X=X[::-1];Z=Z[::-1];nu=nu[::-1]
            i=1+nu[0]-A;l,m=nu[1]+1,nu[2]+1
            g,G=gamma(((A,-1),(i,1),(l+m-A,1)),((i+l+m-A,2),))
            attach(T,'lambda',core,X,Z[-1],0,0,scalar(y)*g*n,combine(G,Gn),lam_scalar(A,l,m))
    return finish(T,True)
def known():return merge(plain(lambda e,m:(eligible(e,m)or standard(e,m))and max(e+m)>=8),rot(lambda e,m:max(e)>=8))
def splitlower():return merge(plain(lambda e,m:max(e+m)<8),rot(lambda e,m:max(e+m)<8))
def cross():return plain(lambda e,m:not eligible(e,m)and not standard(e,m)and max(e)>=8)
def eiks():
    T=defaultdict(dict)
    n,Gn=norm()
    for (E,M),terms in bank().items():
        if M not in ((0,1,7,15),(0,3,7,15)):continue
        for (core,k,X,Z,A,nu,eta),y in terms:
            if M==(0,1,7,15):
                core=core[::-1];X=X[::-1];Z=Z[::-1];nu=nu[::-1]
                i=1+nu[0]-A;l,m=nu[1]+1,nu[2]+1
                v=1+sum(eta)
                g,G=gamma(((A,-1),(i,1),(l+m-A-v,1)),((i+l+m-A-v,2),))
                J=mix(*(shift(rational(l+j-1,A,v)[1],c=sign(j)*comb(m-1,j))for j in range(m)))
            else:
                l,m=nu[1]+1,nu[2]+1
                g,G=gamma(((A,-1),(1-A,1),(l+m-A,1)),((1+l+m-2*A,2),))
                J=lam(A,l,m)
            attach(T,'six',core,X,Z[-1],0,0,scalar(y)*g*n,combine(G,Gn),J)
    return finish(T,True)
def save(name,vals):
    for i,v in vals.items():print(i,v,v.evalf(20),flush=True)
    path=results/f'v20rvjet_FAf_{name}.json'
    path.write_text(json.dumps({j:str(k)for j,k in vals.items()},indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    for tag in sys.argv[1:]or ['known','cross']:
        t=time.time()
        save(tag,{'known':known,'cross':cross,'eiks':eiks,'splitlower':splitlower}[tag]())
        print('elapsed',time.time()-t,flush=True)
