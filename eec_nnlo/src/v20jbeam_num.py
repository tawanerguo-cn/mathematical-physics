from v20jbeam3 import *
import numpy as np
from scipy.special import hyp2f1,beta
from scipy.integrate import quad_vec,solve_ivp
def check(B=.013,Y=.497):
 errs={'t':[],'s':[],'w':[]}
 def v(x):return sum(float(c)*B**i for i,c in enumerate(x.coeffs()))
 def ode(t,U):return B*(p@U/t+q@U/(t-1))
 p,q=[np.array(a,float) for a in tconn()]
 init=np.array([1.,0.,0.,0.])
 sol=solve_ivp(ode,(1-1.e-13,1.e-14),init,dense_output=True,method='DOP853',rtol=2.e-13,atol=2.e-14)
 U=sol.sol
 def integ(fun,a=0):
    lo=Y/2;h=quad_vec(lambda t:B*((Y-t)/Y)**(2*B)*U(t)*fun(t),max(1e-14,a),lo,epsabs=1e-12)[0]
    z=quad_vec(lambda l:B*2**(-2*B)*np.exp(-(1+2*B)*l)*lo*U(Y-lo*np.exp(-l))*fun(Y-lo*np.exp(-l)),0,30,epsabs=1e-12)[0]
    return h+z
 A=integ(lambda t:1/(t-1))
 V=-U(Y)/2
 V+=quad_vec(lambda t:-B*((Y-t)/Y)**(2*B)*(U(t)-U(Y))/(Y-t),1e-14,Y,epsabs=1e-12)[0]
 # Projected examples all have nonnegative t powers.
 all=np.r_[A,V,0]
 fn=tperiods()
 for a,c,d in [(0,0,0),(0,-3,2),(0,-6,3),(1,-3,2),(2,0,0)]:
    test=integ(lambda t:t**a*(1-t)**c*(Y-t)**d)
    got=np.array([sum(v(w)*Y**x*(1-Y)**y*all[j]for (j,x,y),w in fn(k,a,c,d).items())for k in range(4)])
    errs['t'].append(float(np.max(abs(test-got))))
 for w in [.2,.7]:
    H=(1-w)**(7*B);G=B*beta(B,1+6*B)
    S=U(w)[:2]*H
    for n,j,l in [(-1,0,3),(1,0,3),(0,0,4),(-3,3,1)]:
        exact=(1-w)**(7*B+j+l)*B*beta(B+j,1+6*B+l)*hyp2f1(-n,1+6*B+l,1+7*B+j+l,1-w)/G
        got=sum(S[i]*w**k*v(r)for (i,k),r in sint(n,j,l).items())
        errs['s'].append(float(abs(got-exact)))
    for n in [-2,0,2,3]:
        exact=quad_vec(lambda z:B*z**(B+n)*(1-z)**(7*B)*U(z)[:2],w,1,epsabs=1e-12)[0]
        got=np.array([sum((1-w)**(7*B)*w**(B+k)*U(w)[i]*v(r)for (i,k),r in row.items())for row in wint(n)])
        errs['w'].append(float(np.max(abs(got-exact))))
 return dict(b=B,y=Y,errors={k:max(v)for k,v in errs.items()})

def gauss_check():
    from scipy.special import gamma
    B=.013
    def val(w):return sum(float(v)*B**k for k,v in enumerate(w.coeffs()))
    out=[]
    for x,y,r in [(.2,.5,.3),(.425,.18,.395),(.12,.17,.71)]:
        q=x+y;L=r*q;mu=x*y/(r*q*q);v=y*(1-y)/L;z=y*r/(q*(1-y))
        N=gamma(1+B)*gamma(1-2*B)/gamma(1-B)/B
        def D(m):
            return gamma(1+B)*gamma(m-2*B)/gamma(m-B)/B*L**(B-m)*v**(2*B-m)*hyp2f1(m-2*B,B,1+B,z)/N
        def P(m):
            return gamma(1+B)*gamma(m-1-2*B)/gamma(m-B)*L**(B-m)*mu**(1+2*B-m)/N
        M=(L**B*mu**(2*B),D(1)*y*(1-y))
        err=[]
        for m in [1,2,3]:
            for k,g in [(0,P),(-1,D)]:
                a=angles({(1,0,0,0,0,0,0,k,0,m):one})
                w=sum(val(c)*M[i]*np.prod([t**j for t,j in zip([x,y,r,1-x,1-y,q],key)])for (_,i,key),c in a.items())
                err.append(abs(w/g(m)-1))
        out.append(dict(x=x,y=y,r=r,b=B,maxerr=float(max(err))))
    return out

if __name__=='__main__':
    ans=dict(gauss=gauss_check(),arms=[check(.013,.497),check(.009,.313)])
    print(ans)
    assert max(q['maxerr']for q in ans['gauss'])<1.e-11
    assert max(max(q['errors'].values())for q in ans['arms'])<1.e-9
    (results/'v20jbeam_num.json').write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
