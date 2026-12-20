from v20edgemaster import *
def inspect(j7):
    status=[]
    x,y,r,s,a,A,G,P,S,D,X,B,L,K=forms()
    t=ring().gens()[6]
    p=x+y+r
    H=P*X+t*B*K
    F0=P+t*L;F1=P+t*K;U=P+t*(x+s+r*A)
    D+=t*B
    raw=[(x,3),(y,1),(s,-1),(S,-4),(D,1),(H,-2)]
    if j7:raw.extend([(x,-1),(s,3),(S,-1),(p,-1)])
    gain=[(y,1),(s,1),(U,2),(D,-1),(x,-1),(F0,-1),(F1,-1)]
    Q={}
    for f,n in [*raw,*gain,*[(j,0)for j in [x,y,r,s,a,t]]]:add(Q,f,zero(1))
    R=Set(Q)
    for m in [0,1]:
        q,v=R.product(raw+(gain if m else []))
        V=audit(Q,{v:1},[1,2,3,7,6],False)
        bad=sorted(v for v,i,j in V if j<=0)
        expected=[] if m else [[0,0,0,0,-1]]+([] if j7 else [[0,0,1,0,0]])
        assert bad==expected and len(V)==18
        status.append(dict(weight_R=m,rays=len(V),minimal_order=min(j for v,i,j in V),logarithmic=bad))
    return status

import mpmath as mp
def algebra():
    x,y,r,s,a,t,u,v,d,g,k=sy.symbols("x y r s a t u v d g k")
    A=1+a;G=x+r;X=A*x+s;K=A*G+s;P=K+A*y
    L=G+s;B=x+s;D=X+A*y+t*B
    H=P*X+t*B*K;F0=P+t*L;F1=P+t*K;M=P+t*(B+r*A)
    N=D*((1+t)*G+y)-r*s*(1+t)**2
    assert not sy.expand(N*H-y*s*M**2-x*D*F0*F1)
    assert not sy.expand(K*D-y*r*A**2-H)
    # u,v denote squared lengths. d=u.v, g=u.e, k=v.e.
    Q1=x*y+x*r*u+y*r*(u+1-2*g)
    Q2=x*r*u+x*s*v+r*s*(u+v-2*d)
    W=Q1+s*(x*v+y*(v+1-2*k)+r*(u+v-2*d))
    raw=W+a*Q1+t*Q2
    square=r*(D**2*u-2*D*(A*y*g+(1+t)*s*d)+(A*y)**2+2*A*y*(1+t)*s*k+(1+t)**2*s**2*v)
    assert not sy.expand(D*raw-square-(s*N*v-2*s*y*M*k+y*H))
    return True
def local(point):
    mp.mp.dps=70
    x,y,r,s,a,t=map(mp.mpf,point)
    G=x+r;A=1+a;X=A*x+s;K=A*G+s;P=K+A*y
    L=G+s;B=x+s;D=X+A*y+t*B;S=G+y+s
    H=P*X+t*B*K;M=P+t*(B+r*A)
    N=D*((1+t)*G+y)-r*s*(1+t)**2
    lam=y*s*M**2/(N*H)
    v=P*X/H;c=r*y*A*A/(P*X);q=y*s*K/(x*P*X)
    d0=X*L/(B*K);d1=X/B;dm=(x*d0+r*d1)/G
    e0=1-1/d0;e1=1-1/d1
    def dd(a,z):return a+(1-a)*z
    def R(z):return q*z*dd(dm,z)**2/((1+c*z)*dd(d0,z)*dd(d1,z))
    def LV(z):return 3*mp.log1p(c*z)+mp.log1p(-e0*z)+mp.log1p(-e1*z)
    err=[abs(lam/(1-lam)-R(v))]
    for b in (mp.mpf('0.035'),mp.mpc('.031','.044')):
        lhs=x**(3+2*b)*y**(1+4*b)*r**b*s**(b-1)/S**(4+8*b)*D**(1-2*b)*N**(-b)/H**(2-2*b)
        lhs*=P*X/(B*K*v*v)*mp.hyp2f1(2-2*b,b,b+1,lam)/b
        rhs=x**(3+b)*y**(1+4*b)*r**b*s**(b-1)/S**(4+8*b)*K**(3*b-2)/B/P**(2*b)/(d0*d1)**b
        rhs*=v**(2*b-1)*(1+c*v)*mp.exp(-b*LV(v))*mp.hyp2f1(-1+3*b,b,b+1,-R(v))/b
        err.append(abs(lhs/rhs-1))
    j=R(v)
    h=2*j-3*(1+j)*mp.log1p(j)+3*mp.polylog(2,-j)
    err.append(abs(h-mp.diff(lambda b:mp.hyp2f1(2-2*b,b,b+1,lam)*(1-lam)**b,mp.mpf(0),2)/2))
    f=sum(n*(mp.polylog(2,e)+c*(1+(1-e)/e*mp.log1p(-e)))for n,e in [(3,-c),(1,e0),(1,e1)])
    phi=lambda a:(a-1-mp.log(a))/(a-1)**2
    g=q*(1+(x/G)**2*(d0-d1)*phi(d1)+(r/G)**2*(d1-d0)*phi(d0))
    err.append(abs(f+mp.quad(lambda z:(1+c*z)*LV(z)/z,[0,1])))
    err.append(abs(g-mp.quad(lambda z:(1+c*z)*R(z)/z,[0,1])))
    assert max(err)<mp.mpf('1e-54'),err
    return dict(point=point,R=mp.nstr(j,18),max_error=mp.nstr(max(err),10))

def run():
    d=dict(identities=algebra(),rays=[inspect(j)for j in [False,True]],checks=[
       local(point)for point in [(3,2,1,4,5,6),(1,14,3,5,13,2),
         ('0.05',7,5,80,1,4),(4,1,70,'0.015',24,14)]])
    print(d,flush=True)
    (results/'v20edgemaster_check.json').write_text(json.dumps(d,indent=2)+'\n',encoding='utf8')

if __name__=='__main__':run()
