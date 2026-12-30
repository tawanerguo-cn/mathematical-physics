"""Exact finite radial upper-limit conversion in the projected S1 triple sector."""
from v14weld import *
from scipy.special import roots_legendre
def poly():
    # C(h), D(h)+log(h) L(h), L(h) at each of the two symmetry classes of hard edges
    z2=s.Symbol('Z2')
    functions=s.symbols('C0 D0 L0 C1 D1 L1')
    q0,g0,p0=-s.Rational(3,2),-s.Rational(11,6),s.Rational(2,3)
    repl={q:q0,g:g0,p:p0}
    logs=[F*(s.Rational(5,4)-2*z2),F*s.Rational(7,4),2*N*(s.Rational(67,36)-z2),-2*f*s.Rational(13,18)]
    total=0
    for j,Q in enumerate((F,F,N)):
        for k in range(3):
            if k==j:continue
            c,h=edge(j,k)
            X,Y,L=functions[:3] if h==H else functions[3:]
            for (Q0,P,C0,U,_),m in zip(paths,logs):
                if Q!=Q0:continue
                weight=(Q+P-C0)*c/(4*Q*P)
                total+=weight*(P*X*U+D(P)*(Y*U+L*m))
    return unpack(total.subs(repl)),functions,z2
@lru_cache(None)
def matrix():
    v,p,z=poly()
    return np.array([[float(s.expand(x).coeff(y).subs(z,s.pi**2/6))for y in p]for x in v])
def weights(n):
    # coeffs of log(1+t)^1,2,3
    a=mp.mpf(0);d=mp.mpf(0)
    for j in range(1,n+1):
        w=mp.mpf((-1)**(j+1))/j;u=-2*w*a;v=3*w*(a*a-d)
        m=mp.mpf(2)/((j+1)*(j+2))
        yield -2*w/j**2-u/j-m*(v/3+mp.zeta(2)*w),-w/j-m*u/2,m*w
        a+=mp.mpf(1)/j;d+=mp.mpf(1)/j**2
def hard(z):
    @lru_cache(None)
    def I(i,j,k):
        a=3+i+j;b=3+i+k
        return z**i*(1-z)**j*mp.beta(a,b)*mp.hyp2f1(a,a,a+b,z)/2
    def moment(l,n):
        total=0
        for v,c in [((1,-1,-1),2),((0,1,-1),1),((0,-1,1),1)]:
            u=list(v);u[l]+=n
            for k in range(3):total+=c*I(*(u[k:]+u[:k]))
        return total
    return moment
def euler(seq,n):
    a=mp.zero
    for j in range(n-1,-1,-1):
        a+=mp.binomial(n,j+1)/2**n
        yield j,a
def analytic(z,n=64):
    m=hard(z);step=mp.mpf('1e-14')
    terms=[]
    for j,(C0,D0,L0) in enumerate(weights(n),1):
        row=[]
        for l in range(2):
            t=m(l,j+step*mp.j)
            row.extend([C0*t.real,D0*t.real+L0*t.imag/step,L0*t.real])
        terms.append(row)
    return [np.array([float(mp.fsum(a*terms[j][k]for j,a in euler(terms,N)))for k in range(6)])for N in (n//2,n)]
def direct(z,n):
    # Independently integrate the removed strip at b=0 using u=D^(-s).
    v,w=roots_legendre(n)
    t=(v+1)/2;w=w/2
    e=t**4+(1-t)**4; r=t**4/e; k=(1-t)**4/e
    v=t[:,None]**4
    D=1-z*r;Y=k/D
    J=(r*Y)**2/(2*D)*w*4*(t*(1-t))**3/e**2
    i=z*r*Y;j=(1-z)*r/D
    W=w[:,None]*4*t[:,None]**3
    ans=np.zeros(6)
    for A0,B0,H0 in ((j,k,i),(k,i,j),(i,j,k)):
        tree=A0/B0+B0/A0+2*H0/(A0*B0)
        for l,h in enumerate([H0,A0]):
            L=np.log1p(h*v)
            C0=(2*L*np.log(v)-L**2)/v-2*(1-v)*(L**3/3+np.pi**2*L/6)
            D0=-L/v-(1-v)*L**2
            L0=2*(1-v)*L
            ans[3*l:3*l+3]+=[np.sum(W*q*J*tree) for q in (C0,D0+L0*np.log(h),L0)]
    return ans
def angle(z):
    mp.dps=44
    a,b0=analytic(mp.mpf(str(z)))
    # Unfolded t integration; cluster both ends by a symmetric quartic map
    c0=direct(z,88);d0=direct(z,180)
    sc=lambda v:float(max(abs(v-b0)/(1+abs(b0))))
    print(z,sc(a),sc(c0),sc(d0),b0,flush=True)
    return dict(projection=b0.tolist(),shift=(matrix()@b0).tolist(),order_change=sc(a),gauss_low=sc(c0),gauss_high=sc(d0))
if __name__=='__main__':
    from multiprocessing import Pool
    zs=list(pts('v10match'))
    with Pool(4) as pool:rows=pool.map(angle,zs)
    (root/'results/v14shift.json').write_text(json.dumps(dict(scope='S1 external same-leg upper bound S<1 minus u<1. Outer v10 endpoint removal. Not a physical contribution.',colors=names,coeff=list(map(str,poly()[0])),points=dict(zip(zs,rows))),indent=1)+'\n')
