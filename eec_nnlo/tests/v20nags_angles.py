"""General-angle checks of every secondary ring coefficient independently."""
from v20nags_tables import stabilize,basis,spoly,gpoly,Fraction,root,basefile
from v20nags_eval import coeff
from flint import fmpq
import numpy as np, json
def at(f,*args):
    args=tuple(fmpq(x.numerator,x.denominator) for x in args)
    return float(f.n(*args)/f.d(*args))
def run(full=False):
    if not basefile.exists():
        import v20nags_proj
        v20nags_proj.make()
    r=stabilize(basis())
    T=Fraction(3,5);h=Fraction(7,13)
    samples=[]
    for z in [Fraction(1,4),Fraction(3,4)]:
        m=0
        cached={}
        table_error=0
        for key,v in r.items():
            for gs in [False,True]:
                row=(gpoly if gs else spoly)(v,z)
                if not gs:
                    assert (row[2].d//row[3].d)*row[3].d==row[2].d
                for i in range(2 if gs else 3):
                    if gs:
                        a=Fraction(1,2) if i==0 else Fraction(1,60)
                        b=Fraction(1,2)
                        g=a*b
                        W=a+z*(1-a)*(1-b)
                    else:
                        X=Fraction(1,3);Y=(1-X)/(1-z*X)
                        g=z*X*Y
                        W=[(g+z*X)/2,(1+z*Y)/2,z*(X+Y)/2][i]
                        a,b=g,W
                    y=h*(1-T)*(1-T*g)/(1-T*W)
                    E=T*(1+g);k=T*W;s=T*T*g
                    vals=[at(f,E,k,s,y)for f in v]
                    pol=at(row[i],T,a,b,y)
                    if full and (gs,i) not in cached:
                        def ar(x):return np.array([[float(x)]])
                        cached[gs,i]=coeff(gs,i,ar(T).ravel(),ar(a if gs else X),ar(b if gs else Fraction(1,2)),
                                           ar(h).ravel(),ar(g),ar(W),z)
                    if not gs and i==2:pol+=float(Y-X)*at(row[3],T,a,b,y)
                    if full:
                        val=cached[gs,i][key].item()
                        err=abs(pol-val)/(1+abs(pol))
                        assert err<1e-7,(z,gs,i,key,err,val,pol)
                        table_error=max(table_error,err)
                    cp=np.cos(2*np.pi*(np.arange(1024)+.5)/1024)
                    if gs:
                        assert (W**2-z*(1+g)*W+z*g<0)==bool(i)
                        K=z*E+(1-2*z)*k;J=4*z*(1-z)*(k*(E-k)-s)
                        x=float(s/(K*K-J))*(float(K)+np.sqrt(float(J))*cp)
                        Z=2*x-float(E)
                        j=2*float(z/k)*x-1
                        weight=x*x
                    else:
                        Z=T*(Y-X);Zc=E-2*s/k;R=T*(1-g)
                        j=float(Z*Zc/R**2)+np.sqrt(float((1-Z**2/R**2)*(1-Zc**2/R**2)))*cp
                        Z=float(Z);weight=1
                    a0,a1,a2,a3,b0,b1,b2,b3=vals
                    ref=np.mean(weight*(a0+a1*Z**2+a2*Z*j+a3*j*j+
                                (b0+b1*Z**2+b2*Z*j+b3*Z**3*j)/(1-j*j)))
                    rel=abs(pol-ref)/(1+abs(pol))
                    assert rel<1e-7,(z,key,gs,i,ref,pol,rel)
                    m=max(m,float(rel))
        print(z,m,table_error,flush=True)
        samples.append(dict(z=str(z),columns=len(r),pieces=5,max_scaled_error=m))
        if full:samples[-1]['table_max_scaled_error']=table_error
    target='v20nags_angles_full' if full else 'v20nags_angles'
    (root/f'results/{target}.json').write_text(json.dumps(samples,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    import sys
    run('--tables'in sys.argv)

