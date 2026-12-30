"""Two-dimensional PP integration after the exact angular average.
Input spin T_W, T_Y. Include all measure factors except A_R,A_Y and 1/epsilon."""
from v4g_pp import kernels,mp,ROOT
from math import factorial,comb
import numpy as np
import json

L=np.longdouble
def multiply(a,b,n=5):
    return np.stack([sum(a[i]*b[j-i] for i in range(j+1)) for j in range(n)])

def exponential(a):
    return np.stack([a**i/factorial(i) for i in range(5)])

def grid(n):
    t,w=np.polynomial.legendre.leggauss(n)
    t=(1+t.astype(L))/2
    p=4
    s=t**p+(1-t)**p
    return t**p/s,(1-t)**p/s,w.astype(L)*p*(t*(1-t))**(p-1)/(2*s*s)

def serie(fn):
    return np.array([L(str(t)) for t in mp.taylor(fn,mp.mpf(0),4)])

def poly(tab,a,B,G,f):
    out=np.zeros((5,*a.shape),dtype=L)
    def powers(x):
        v=[1]
        for i in range(9):v.append(x*v[-1])
        return v
    A,X,Y,F=map(powers,(a,B,G,f))
    for p,q,i,j,k,m,r in tab:
        v=A[i]*X[j]*Y[k]*F[m]*(L(p)/q)
        for t in range(r+1):out[t]+=v*comb(r,t)*4**(r-t)*(-2)**t
    return out

def HG(ms,z):
    Z=mp.mpf(str(z))
    def data(m):
        m=mp.mpf(str(m))
        if not m:
            H=[-Z/(1-Z)]*4
        else:H=[mp.polylog(i,-Z*m/(1-Z))/m for i in range(1,5)]
        return [0,*[L(str(v-(2*H[i-1] if i else 0))) for i,v in enumerate(H)]]
    return np.array([data(m) for m in ms],dtype=L).T[:,:,None]

def integral(z,n=64):
    z=L(str(z))
    t,s,wt=grid(n)
    ms=np.r_[L(0),t]
    m=ms[:,None];r=np.r_[L(1),s][:,None]
    x=r*t
    u=1-z*x
    y=r*s/u
    a=z*x*y
    w=1-z+z*m
    B=x*w/u;G=r*s;U=(m+(1-z)*x)/u;V=G+m
    T=B*G
    jac=r/(2*u*w*w)
    exponent=exponential(-2*np.log(x*y))
    arg=HG(ms,z)
    with mp.workdps(50):
        Z=mp.mpf(str(z))
        norm=serie(lambda e:mp.exp(3*mp.euler*e)*mp.cospi(e)*mp.gamma(1+e)*mp.gamma(1-e)**2/
            ((1-e)*mp.gamma(2-2*e)**2)*(Z*(1-Z))**(-e))
    inv=np.array([0,*[L(2)**j/L(3)**(j+1) for j in range(4)]])
    pole=np.array([-2,6,-4,0,0],dtype=L)
    out=[]
    for R,P,H in kernels():
        raw=(multiply(inv,poly(R,a,B,G,m))/(U*V)**2+
             multiply(pole,poly(P,a,B,G,m))/(U*V)+
             multiply(arg,poly(H,a,B,G,m))*T**2/(U*V))
        acc=multiply(raw,exponent)*jac
        sub=(acc[:,1:,:]-acc[:,0:1,:])*(wt/t)[:,None]
        reg=multiply(sub,exponential(-2*np.log(t[:,None])))
        val=-acc[:,0,:]/2
        val[1:]+=np.sum(reg[:4],axis=1)
        out.append(multiply(np.sum(val*wt,axis=1),norm))
    return np.stack(out)

def cols(z,n):
    W,Y=integral(z,n)
    R=serie(lambda e:-(9-18*e+4*e**2)/(4*(3-2*e)))
    y=serie(lambda e:-mp.mpf('0.5')+3*e/4)
    b=serie(lambda e:-4*e**2/((2-2*e)*(3-2*e)))
    return {k:list(map(float,u)) for k,u in [('W',W),('Y',Y),('FAA',multiply(W,R)+multiply(Y,y)),('FAf',multiply(W,b))]}
def generate():
    from ibp_three import tree
    from ca3 import pp_ss
    mp.dps=40
    result={'description':'PP only. W,Y coefficients eps^(-2..2) with explicit 1/eps and rational loop factors removed. FAA,FAf coefficients eps^(-4..0). MSbar Q=1, Born normalized. Numerical tensor Gauss after analytic angular integration. Not certified errors.',
       'points':{}}
    for z in ('.5','.01','.05','.1','.25','.75','.9','.95','.99'):
        nq=(48,72,96)
        data={'n'+str(n):cols(z,n) for n in nq}
        mid,high=[data['n'+str(n)] for n in nq[1:]]
        data['high_minus_middle']={k:[float(u-v) for u,v in zip(high[k],mid[k])] for k in high}
        A0,A1=mp.taylor(lambda e:tree(z,e)[0],mp.mpf(0),1)
        refs=[A0/6,pp_ss(z)[0]+19*A0/18+A1/6]
        data['FAf_high_minus_ca3']=[float(v-u) for u,v in zip(refs,high['FAf'][3:])]
        data['A0_pp']=float(A0)
        print(z,high['FAA'],data['high_minus_middle']['FAA'][-1],data['FAf_high_minus_ca3'],flush=True)
        result['points'][z]=data
    (ROOT/'results'/'v4g_pp_integral.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':generate()
