"""Direct 4D integration of a one-mass box with the remaining Y beta analytic."""
from v19rv_integral import *
from scipy.special import roots_jacobi,beta,gamma
def quad(h,n):
    rule=lambda a,b:roots_jacobi(n,b-1,a-1)
    def betaquad(a,b):
        x,w=rule(a,b);return (x+1)/2,w/w.sum()*beta(a,b)
    p,f=betaquad(h+1,2*h+2);v,g=betaquad(h+1,h+1)
    t,j=betaquad(1,2);u,k=betaquad(2,2)
    P=p[:,None];Q=(1-P)*v
    A=3-h;pref=gamma(A)*beta(3-A,4-A)*gamma(3*h)/gamma(h)**3
    ans=0
    for x,y in zip(t,j):
        F=x*u[:,None,None]+x*(1-u[:,None,None])*P+(1-x)*u[:,None,None]*Q
        ans+=y*(k@((F**(-A))@g@f))
    return ans*pref
def run():
    rows=[]
    ctx.prec=190
    for h in (2.61,2.86):
        f=evaluator(C(str(h)),108)
        ref=float(f((1,1,1),0,(0,1,1,1),(1,1,1)).real.mid())
        for n in (16,32,64):
            t=quad(h,n);r=abs(t/ref-1)
            print(h,n,t,ref,r,flush=True)
            rows.append([h,n,t,ref,r])
    (root/'results/v19rv_check.json').write_text(json.dumps(rows,indent=1)+'\n')
if __name__=='__main__':run()
