"""Compare exact moving-pole pushes to specialization before any partial fractions."""
from v20rvjet_probe import *
from pathlib import Path
def elementary():
    from mpmath import mp
    from v20jric_p import rows
    with mp.workdps(59):
        X,Y,a,h=map(mp.mpf,('0.47','1.36','0.84','1.27'))
        S=1+X+Y;H=1+h;U=H*X+Y;D0=(1+a)*U+H;D1=D0+h*U
        B=(1+a)*S/a
        b=mp.mpf(1)/3
        g=mp.hyp2f1(1,b,1+2*b,1-B)/2
        def fun(t):
            d=t**3+(1-t)**3
            return 3*d**(-2*b)/(1+(B-1)*t**3/d)
        actual=mp.quad(fun,[0,1])*(1+a)**(1-b)/a
        theory=mp.beta(b,b)*(1+a)**(-b)/S*(1+(B-1)*g)
        assert abs(actual-theory)<mp.mpf('1e-50')
        b=-mp.mpf(1)/4;z=-h*U/D0
        for ratio in (X/Y,Y/X,1+X):
            expected=mp.hyp2f1(1,-2*b,1-2*b,1/(1+ratio))/(1+ratio)
            integral=-4*b*mp.quad(lambda t:1/(1+ratio-t*t),[0,1])
            assert abs(integral-expected)<mp.mpf('1e-50')
        pairs=sorted({key[-2:]for key in rows(2)})
        for m,y in pairs:
            fun=lambda t:2*(D1-h*t*t*U)**(2*b+m)*((1+a+h*(1-t*t))*Y+H)**y
            actual=mp.quad(fun,[0,1]);theory=mp.zero
            for q in range(y+1):
                k=m+q
                w=comb(y,q)*Y**q*(H*H*X)**(y-q)/U**y
                if k==0:
                    theory-=w*D0**(2*b)*mp.hyp2f1(1,-2*b,1-2*b,z)/(2*b)
                else:
                    theory+=w*D0**(2*b)*D1**k*mp.fsum(comb(-k-1,j)*(-z)**j/(j-2*b)for j in range(-k))
            assert abs(actual-theory)<mp.mpf('1e-50'),(m,y,actual,theory)
        print('checked d and c',len(pairs),flush=True)
def check():
    G=chain2()
    T=pack(weights(),2)
    for e in G:
        params=(3,4,7,3,11,5,1)
        if not (results/f'v20rvjet_d2c_{e.name}.json').exists():
            raise FileNotFoundError(e.name)
        U=probe(e,T,params)
        assert U is not None
        T=load(e)
        Z={}
        for (p,k),v in T.items():
            addterm(Z,((),k),v*prod((Q(P[i](*params))**n for i,n in p),start=Q(1)))
        for k in range(e.d):
            assert not (Z.get(((),k),Series([0],prec=NQ))-U.get(((),k),Series([0],prec=NQ))).length(),(e.name,k)
        print('checked',e.name,e.d,shape(T),flush=True)
if __name__=='__main__':elementary();check()

