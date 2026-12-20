"""Integrate the four-dimensional mixed-face leading model at fixed angle and fraction."""
from v14mixed import *
from scipy.special import roots_legendre
def coefficients(x,F,N,f):
    H,A=geom()[2:]
    m=min(A);lm=np.log(m)
    out=np.zeros(3,R)
    for g in range(3):
        Q=N if g==0 else F
        def color(i,j):return N if g in (i,j) else 2*F-N
        a,b=[i for i in range(3) if i!=g]
        T=(2*H[a,b]+H[a,g]**2+H[b,g]**2)/(H[a,g]*H[b,g])
        X=x*(1-x);q,h,v=1/X-R(3)/2,1/X-2+X,1-2*X
        p=F*q if g else N*h+f*v
        D=-F*R(3)/2 if g else -N*R(11)/6+f*R(2)/3
        def ratios(i,j):
            l=H[i,j]
            if i==0: # hard emitter is a daughter, hard spectator external
                return sum(Y*(A[0]+A[j])/(r*A[0]+A[j])*weight for r,weight,Y in daughter)
            if j==0:
                return sum(Y*r*(A[0]+A[i])/(A[i]+r*A[0])*weight for r,weight,Y in daughter)
            return p
        daughter=[]
        for P,C,Y in (branches(Q,x,F,N,f) if g else [(N,N,N*h),(F,F,f*v)]):
            daughter.extend([(x,(Q+P-C)/(2*Q),Y),(1-x,(Q+C-P)/(2*Q),Y)])
        for i,j in ds:
            E=T/3*color(i,j)*H[i,j]/(A[i]*A[j])
            total=0
            for l,k in [(i,j),(j,i)]:
                coef=ratios(l,k)*A[k]/(A[l]+A[k])
                total+=coef
                out[0]+=E*coef*np.log(A[l]/H[l,k])
                if k==0:
                    out[0]-=E*sum(Y*r*A[0]/(A[l]+r*A[0])*weight*np.log(r) for r,weight,Y in daughter)
            assert abs(total-p)<1e-14*(1+abs(p))
            for k in (1,2,3):
                W=(N*(i==0)) if k==3 else color(0,k)-N*((0,k)==(i,j))
                L=lm+np.log(A[0] if k==3 else H[0,k])
                out-=E*W/(2*Q)*np.array([(p-D)*L+Q*(lm*lm+pi*pi/6),p*(k==3)+2*Q*lm-D*(1+(k==3)),Q])
    return out
def numeric(x,w,n):
    H,A=geom()[2:]
    cuts={w*w*A[0]*min(A),w*H[0,1]*min(A),w*H[0,2]*min(A)}
    for i,j in permutations(range(3),2):
        for a in ([x,1-x] if j==0 else [1]):
            cuts.add(w*A[i]/(H[i,j]*a))
    cuts=sorted(cuts)
    assert cuts[-1]<1
    U,W=roots_legendre(n)
    def diff(v):
        y=predict(x,v,w)
        return y[:,0]-y[:,1:4].sum(1)
    out=np.zeros(5,R)
    a=cuts[0]
    # No constant term in the first interval. The numerator here is quadratic.
    for t in [R('.25'),R('.75')]:out+=diff(a*t)/(2*t)
    for a,b in zip(cuts,cuts[1:]):
        l=np.log(b/a)/2
        for t,q in zip(U,W):out+=diff(a*np.exp(l*(1+t)))*q*l
    assert np.max(abs(diff((cuts[-1]+1)/2)))<1e-11
    return out
def run():
    rows=[]
    for x in map(R,['.23','.39','.76']):
        C=iv@np.array([coefficients(x,*v) for v in samples])
        for w in map(R,['.009','.000001']):
            L=np.log(w)
            z=C@np.array([1,L,L*L])
            y=numeric(x,w,24)
            err=float(max(abs(y-z)/(1+abs(z))))
            print(x,w,err,flush=True)
            rows.append(dict(x=float(x),w=float(w),coeff=C.astype(float).tolist(),direct=y.astype(float).tolist(),error=err))
    return rows
if __name__=='__main__':
    (root/'results/v14strip.json').write_text(json.dumps(dict(scope='fixed generic angles and fraction, d=4 projected mixed layer only. Constant through log^2 w.',colors=cols,rows=run()),indent=1)+'\n')
