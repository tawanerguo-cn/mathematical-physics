"""Independent centre-angle check for shape 583 in a convergent spacetime dimension."""
from v20cl_check import np,beta,gamma,jac
from scipy.special import hyp2f1
from v20rb7_solve import ctx,C,data,compile_table,transfer,time,root
import json

def direct(h,z,n):
    U=2*h+1
    x,J=jac(n,U-2,U+2*h-4)
    J*=x**2*(1-x)**4
    v,L=jac(n,U-2,2*h-2)
    L*=v**2*(1-v)**2
    w,M=jac(n,2*h,h-2)
    M*=(1-w)**2
    t,I=jac(n,h,h,True)
    c,K=jac(n,h-.5,h-.5,True)
    v,L,w,M,t,I,c,K=[a.reshape([n if i==k//2 else 1 for i in range(4)]) for k,a in enumerate([v,L,w,M,t,I,2*c-1,K])]
    value=0
    for a,j in zip(x,J):
        y=(1-a)*v/(1-z*a);mass=(1-a)*(1-v)
        g=z*a*y;A=a-g;B=y-g
        Z=z*mass/((1-z*a)*(1-z*y))
        q=A*t*w
        d=B*(t+Z-2*t*Z-2*np.sqrt(t*(1-t)*Z*(1-Z))*c)*w
        a0=A-q;a1=B-d;a4=mass*w
        R=mass*(1-w)
        D=R*q/(a0*a4);F=R*d/(a1*a4)
        mu=g+a0+a1+R
        H=g+(a0+a1)/2
        p2=((a0+a1)/2)**2-R*g
        arg=p2/H**2
        av1=hyp2f1(.5,1,h+.5,arg)/H
        av2=hyp2f1(1,1.5,h+.5,arg)/H**2
        dot=(a0*(1-2*D)+a1*(1-2*F))/2
        # A7 = H + n.P, s34 = a4/2 (1 - n.e4), P.e4=dot.
        d2=a4/2*(av2-dot/p2*(av1-H*av2))
        weight=j*L/(1-z*a)**U*M*I*K/mu**2
        value+=np.sum(weight*((1-mu)*(mu*av2-av1)-mu*d2))
    norm=(np.exp(-3*np.euler_gamma*(h-1))/h*(gamma(h)/gamma(2*h))**3*(z*(1-z))**(h-1)/beta(h,h)/2)
    b=h-1
    return float(value*norm*(27+72*b+63*b**2+18*b**3)/4)

def run(h=5.37):
    ctx.prec=410
    st=time.monotonic()
    tab=compile_table(data((583,)))
    val=transfer(C(str(h)),tab,218,('0.5',),'1e-20')[583,'FAA']['0.5']
    print('Fuchs',val.str(14),time.monotonic()-st,flush=True)
    row=dict(h=h,z=.5,shape=583,N=218,shift='1e-20',fuchs=float(val.real),direct=[])
    for n in (8,12,16):
        v=direct(h,.5,n)
        err=abs(v/float(val.real)-1)
        row['direct'].append(dict(n=n,value=v,relative=err))
        print(n,v,err,time.monotonic()-st,flush=True)
    return row

if __name__=='__main__':
    row=run()
    (root/'results/v20rb7_check.json').write_text(json.dumps(row,indent=2)+'\n',encoding='utf-8')
