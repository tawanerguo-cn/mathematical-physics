"""Exact D-dimensional average over the two unobserved gluons for pair 12."""
from v4g_reduced import *
from collections import defaultdict
from mpmath import mp

B,G=c,d
t=(D-2)/2
V1,V2=B+f,G+f
H=B*G-a*f
T=B*G
fac=2*t*(2*t+1)
def numerator(P):
    sub=P.compose(a,b,B-b,G-h,h,f,D)
    mat=defaultdict(lambda:ctx.constant(0))
    for key,z in sub.terms():
        i,j=int(key[1]),int(key[4])
        q,r=min(i,j),max(i,j)
        mat[q,r]+=ctx.from_dict({(key[0],0,key[2]+i,key[3]+j,0,key[5],key[6]):z})
    assert set(mat).issubset({(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2)})
    C=mat[0,0]
    # Keep the separate collinear pole of the Y projection.
    pole=(2*(C/H)*T**3+mat[0,1]*T**2+mat[0,2]*H*T+mat[0,3]*H**2)
    rat=(fac*(mat[0,2]*(T-2*H)*T+mat[0,3]*(T**2/2-2*H**2)+
              (mat[1,1]+mat[1,2]/2)*T**2)
         +2*(2*t+1)*mat[0,3]*H*(T-H)
         +t*((t+1)*mat[1,3]*T+((t+1)*T-H)*mat[2,2])*T)
    hg=2*(C/H)*T
    return rat/((D-2)*f*T),pole/((D-2)*f*T*V1*V2),hg/(T*V1*V2)

@lru_cache(None)
def rows():
    P,Q,S=build()
    return [numerator(2*P),numerator(Q+S)]


def compact(P):
    return [[int(t.p),int(t.q),int(k[0]),int(k[2]),int(k[3]),int(k[5]),int(k[6])] for k,t in P.terms()]

@lru_cache(None)
def kernels():
    return tuple(tuple(compact(v) for v in rec) for rec in rows())

def poly(tab,a,B,G,f,D):
    return mp.fsum(mp.mpf(p)/q*a**i*B**j*G**k*f**m*D**n for p,q,i,j,k,m,n in tab)

def parts(a,B,G,f,D):
    """Coefficients of 1, A=2(D-3)/(D-4), and H(D,R)."""
    U,V=B+f,G+f
    T=B*G
    return [(poly(v,a,B,G,f,D)/((D-1)*T**2*f*U**2*V**2),
             poly(p,a,B,G,f,D)*(D-2)/(T**2*f*U*V),
             poly(w,a,B,G,f,D)/(f**2*U*V)) for v,p,w in kernels()]

def angular(a,B,G,f,D):
    """Normalized PP angular average. At D=4 the Y component has a pole."""
    a,B,G,f,D=map(mp.mpf,(a,B,G,f,D))
    t=(D-2)/2
    u=a*f/(B*G)
    H=-(2*t-1)*u/t*mp.hyp2f1(1,1,t+1,u)
    if D==4:raise ValueError('Y has a collinear pole at D=4, use laurent')
    return tuple(v+p*(2*t-1)/(t-1)+w*H for v,p,w in parts(a,B,G,f,D))

def laurent(a,B,G,f,order=3):
    """For W,Y, return coefficients of eps^(-1)...eps^order at D=4-2eps."""
    a,B,G,f=map(mp.mpf,(a,B,G,f))
    u=a*f/(B*G)
    L=[mp.polylog(j+1,-u/(1-u)) for j in range(order+1)]
    H=[q-(2*L[j-1] if j else 0) for j,q in enumerate(L)]
    out=[]
    for idx in (0,1):
        def coeff(channel,n):
            return mp.diff(lambda e:parts(a,B,G,f,4-2*e)[idx][channel],0,n)/mp.factorial(n)
        pp=[coeff(1,j) for j in range(order+2)]
        wg=[coeff(2,j) for j in range(order+1)]
        vals=[-pp[0]]
        for j in range(order+1):
            vals.append(coeff(0,j)+2*pp[j]-pp[j+1]+sum(H[j-i]*wg[i] for i in range(j+1)))
        out.append(vals)
    return out

def save():
    assert not rows()[0][1] and rows()[1][1]
    data={'args':['a','B','G','f','D'],'W':kernels()[0],'Y':kernels()[1]}
    (ROOT/'results'/'v4g_pp.json').write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':save()
