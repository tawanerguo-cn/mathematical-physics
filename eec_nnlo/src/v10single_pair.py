"""Nested daughter-collinear limit under parent collinear splitting."""
from v10single import *
def pair(n,d):
    # x now stands for x/(x+y), y for x+y, u for angular perturbation
    r=1-y
    args=[O,O,a,x+u,1-x-u-a,x*y,(1-x)*y,H,J,K,e]
    p=n.compose(*args)
    q=d.compose(*args)
    order=min(t[2] for t,c0 in q.terms())
    def jet(p,i,j):
        return T.from_dict({(0,0,0)+t[3:]:w for t,w in p.terms() if t[0]==i and t[2]==j})
    den=jet(q,0,order)
    h=1-e
    assert order in (1,2)
    if order==1:return jet(p,0,0),den
    assert not jet(p,0,0) and not jet(p,1,0)
    return jet(p,0,1)*h*y+2*x*(1-x)*r*jet(p,2,0),den*h*y

mapping={'FFF_Q':('Q','q'),'FFA_Q':('R','g'),'FAA_G':('g','g'),
         'FFf_Q':('R','f'),'FFf_G':('f','q'),'FAf_G':('g','f')}
def split(k,p,q,s):
    # P(p/(p+q)) with epsilon s
    r=p+q;h=1-s
    return {'Q':(r*r+p*p-s*q*q,q*r),
            'R':(r*r+q*q-s*p*p,p*r),
            'g':(2*(r*r-p*q)**2,r*r*p*q),
            'f':(2*h*r*r-4*p*q,h*r*r),
            'q':(2*r*r-(3+s)*p*q,p*q)}[k]
def ap(t,u,d,k,l):
    Z=[I,t,t*u];D=sum(Z)
    rat=O,I
    for j in range(3):
        p,q,w=Z[j],Z[(j+1)%3],Z[(j+2)%3]
        n,b1=split(k,p+q,w,-d);m,b2=split(l,p,q,-d)
        rat=add(rat,((1+2*d)*n*m*t*t*u,6*D**2*(p+q)*b1*b2))
    return rat
def verify_ap():
    raw=json.loads((root/'results/v9ordered.json').read_text())
    out={}
    for key,(n,d) in load().items():
        pn,pd=pair(n,d);k,l=mapping[key]
        q,r=split(k,y,1-y,e);w,t=split(l,x,1-x,e)
        assert 6*pn*r*t==pd*q*w
        a0,b0=ap(x,y,e,k,l)
        c0=b0.subs({5:0,6:0,10:0}).leading_coefficient()
        a0,b0=a0/c0,b0/c0
        factors=b0.factor()[1]
        assert all(p in [1+x,1+y,1+x*y,1+x+x*y,1+e] for p,n in factors)
        def zero(p):return p.subs({10:0})
        v=(-zero(a0),zero(b0))
        for row in raw[key]:v=add(v,tuple(zero(read(w)) for w in row))
        assert not v[0],key
        log(key,len(a0),factors)
        out[key]=[str(a0),str(b0)]
    return out
import numpy as np
from v9tc import R,angular,exp,mul,rational,weights
def verify_boundaries(aps):

    raw=json.loads((root/'results/v9ordered.json').read_text())
    def proj(key,index):
        def at(row):return tuple(read(f).subs({index:0}) for f in row)
        w=tuple(map(at,raw[key]))
        a0,b0=at(aps[key])
        if index==6:
            q=(-a0,b0)
            for z in w:q=add(q,z)
            assert not q[0]
        F=add(w[3],(-a0,b0))
        return w[0],w[1],add(w[2],F)
    data={}
    for key in mapping:
        proj(key,6)
        data[key]=proj(key,5)
    for a0,b0 in [('FFF_Q',None),('FFA_Q','FAA_G'),('FFf_Q','FAf_G'),('FFf_G',None)]:
        for i,(p,q) in enumerate(data[a0]):
            v,w=data[b0][i] if b0 else (O,I)
            assert v*q==w*p
def integ(k,r,s,d):
    # ∫ z^(r-1) (1-z)^(s-1) P_k(z)
    B=mp.beta
    if k=='Q':return B(r,s-1)+B(r+2,s-1)+d*B(r,s+1)
    if k=='R':return integ('Q',s,r,d)
    if k=='q':return 2*B(r-1,s-1)-(3-d)*B(r,s)
    if k=='g':return 2*B(r-1,s-1)-4*B(r,s)+2*B(r+1,s+1)
    if k=='f':return 2*B(r,s)-4/(1+d)*B(r+1,s+1)
    raise ValueError(k)
def ap_integ(key,d):
    k,l=mapping[key];h=1+d
    return mp.exp(-2*mp.euler*d)*d*d/(4*mp.gamma(1+2*d))*integ(k,1+2*d,h,d)*integ(l,h,h,d)
def u_integ(key,d):
    k,ca,cb=rules[key]
    def jet(m):return d*sum(q*moment(i,m,d,True) for i,q in enumerate(coeff(k,d)) if q)
    return cb*mp.exp(-2*mp.euler*d)/mp.gamma(1+2*d)*(mp.gamma(1+d)*mp.gamma(1-d)*jet(2)/2-jet(3))
def contour(key,func,n=24,r=mp.mpf('.019')):
    c=[mp.expjpi(mp.mpf(2*j)/n) for j in range(n)]
    v=[func(key,r*q) for q in c]
    return np.array([R(str(mp.re(mp.fsum(z*p**(-k) for z,p in zip(v,c))/(n*(-r)**k)))) for k in range(5)])
def integrate(aps,n):
    # return Laurent coefficients from eps^-4 through eps^0
    grid,w=weights(n)
    t,u=np.meshgrid(np.r_[R(0),grid],np.r_[R(0),grid],indexing='ij')
    D=1+t+t*u;E=exp(-3*np.log(D))
    G,g=angular(t,u,D)
    pref=np.array([R(str(z)) for z in mp.taylor(lambda b:3*mp.exp(-2*mp.euler*b)/mp.gamma(2+2*b),0,4)])
    def intg(v,m,i):
        W=w*np.array([R(m)**(k-1) for k in range(5)])[:,None]
        W=W[:,:,None] if i==1 and v.ndim==3 else W
        return mul(v,W).sum(axis=i)
    def full(v,m):
        return intg(intg(v[:,1:,1:],m,2),2,1)
    def coeff(v):
        return mul(pref,v)*np.array([1,-1,1,-1,1],dtype=R)
    out={}
    for key,items in json.loads((root/'results/v9ordered.json').read_text()).items():
        f=[rational(pair,t,u) for pair in items]
        C=mul(rational(aps[key],t,u),E)
        A=mul(sum(mul(k,v) for k,v in zip(f,G)),E)-C
        B=mul(mul(f[0],g),E)
        assert np.abs(A[0]+B[0]).max()<1.e-13
        # exactly eliminate the analytic cancellation 
        A[0]=-B[0]
        apnum=coeff(full(C,1))
        tproj=coeff((intg(A[:,0,1:],1,1)+intg(B[:,0,1:],2,1))/2)
        uproj=coeff(intg((A[:,1:,0]-A[:,0:1,0])+(B[:,1:,0]-B[:,0:1,0])/2,2,1))
        def delta(f):
            return f[:,1:,1:]-f[:,0:1,1:]-f[:,1:,0:1]+f[:,0:1,0:1]
        # two differences each vanish on the axes. Eliminate the poles in the quadrature weights themselves.
        # For functions which vanish at zero, include zero as interpolation node to strip the pole exactly.
        def intdiff(f,m,i):
            # (integral z^md interpolation of f(z)/z) via shifted legendre moments
            W=regular[m]
            return mul(f,W).sum(axis=i)
        regular={}
        for m in (1,2):
            # Integral of z^(m d) shifted Legendre P_j, d-expanded.
            leg=np.polynomial.legendre.legvander(2*grid-1,n)
            dg=n*(leg[:,n-1]-(2*grid-1)*leg[:,n])/(4*grid*(1-grid))
            wg=1/(4*grid*(1-grid)*dg**2)
            acc=np.zeros((5,n),dtype=R)
            vec=np.array([(-R(m))**i for i in range(5)])
            for j in range(n):
                acc+=(2*j+1)*vec[:,None]*wg*leg[:,j]
                vec=mul(vec,[-R(j)/(j+2),*[2*R(j+1)/(j+2)**2*m*(-R(m)/(j+2))**(k-1) for k in range(1,5)]])
            regular[m]=acc/grid
        residual=coeff(sum(intdiff(intdiff(delta(r),m,2),2,1) for m,r in [(1,A),(2,B)]))
        re=np.r_[R(0),R(0),residual[:3]]
        assert abs(re[2])<1e-12
        re[:3]=0
        out[key]=dict(ap=apnum,t=tproj,u_after_t=uproj,remainder=re,total=apnum+tproj+uproj+re)
    return out
def run():
    mp.dps=46
    aps=verify_ap()
    verify_boundaries(aps)
    original=json.loads((root/'results/v9tc.json').read_text())
    low=integrate(aps,27);high=integrate(aps,41)
    tbl={}
    def diff(x,y):return float(max(abs(x-y)/(1+abs(y))))
    for key,row in high.items():
        p=contour(key,ap_integ)
        q=contour(key,u_integ)
        err=[diff(row['ap'],p),diff(row['u_after_t'],q),
             diff(row['total'],np.array(original[key]['high'])),max(diff(low[key][k],v) for k,v in row.items())]
        log(key,'ap',p,'t',row['t'],'u',q,'res',row['remainder'],'err',err)
        tbl[key]=dict(**{k:v.astype(float).tolist() for k,v in row.items()},ap_exact=p.astype(float).tolist(),u_after_t_exact=q.astype(float).tolist(),checks=err)
    return tbl
if __name__=='__main__':
    out=run()
    assert max(max(row['checks']) for row in out.values())<1e-9
    (root/'results/v10single_pair.json').write_text(json.dumps(dict(note='Per-parent triple-collinear extension only. No matching to other sectors.',powers=[-4,-3,-2,-1,0],kernels=out),indent=1)+'\n')
