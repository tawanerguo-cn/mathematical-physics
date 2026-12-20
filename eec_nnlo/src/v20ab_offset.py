"""Analytic zero-mass correction and independent coefficient tail bounds."""
from pathlib import Path
import json
from flint import arb,arb_series,ctx
from math import factorial
ROOT=Path(__file__).resolve().parents[1]

def analytic(z,dps=40):
    """Return [A0,L(T log S),L(T log^2 S),L(T log^3 S),Delta_M] as balls."""
    cap=ctx.cap
    try:
        with ctx.workdps(dps+22):
            ctx.cap=4
            z=arb(str(z))
            if not 0<z<1:raise ValueError('open z')
            rho=arb('.25')
            target=arb(10)**(-dps-4)
            y=arb_series([0,1])
            def term(a,b,c):
                b=arb_series([b]) if isinstance(b,int) else b
                c=arb_series([c]) if isinstance(c,int) else c
                h=3+b+c;k=3+a+c
                hp=h[0]+rho*h[1]
                hm=h[0]-rho*h[1]
                km=k[0]-rho*k[1]
                pref=((1-z).log()*b+z.log()*c).exp()/2
                f=pref*h.gamma()*k.gamma()/(h+k).gamma()
                major=(1-z)**(b[0]-rho*b[1])*z**(c[0]-rho*c[1])*hm.gamma()*km.gamma()/(2*(hm+km).gamma())
                a0=f
                for n in range(1000000):
                    if n%32==0:
                        # Uniform in |j|=rho and all n'>=n.
                        r=z*(1+(hp-1)/(n+1))**2
                        if r<1 and major*r/(1-r)<target:
                            tail=major*r/(1-r)
                            return [factorial(i)*(a0[i]+arb(0,tail/rho**i)) for i in range(4)]
                    f*=z*(n+h)**2/((n+1)*(n+h+k))
                    a0+=f
                    major*=z*(n+hp)**2/((n+1)*(n+hm+km))
                raise ArithmeticError('series cap')
            fs=[term(1,-1,y),term(-1,1,y),term(-1,-1,y+1),
                term(1,y,-1),term(-1,y,1),term(-1,y+1,-1)]
            coeff=[sum(x*k for x,k in zip(a,[1,1,2,2,2,4])) for a in zip(*fs)]
            a,b,c,d=coeff
            shift=2*(-d/3+3*c/2-(5-arb.pi()**2/3)*b-a*(6*arb(3).zeta()+arb.pi()**2/2-arb(19)/2))/3
            return coeff+[shift]
    finally:
        ctx.cap=cap

def check():
    from v20ab_full import exact_offset
    rows=[]
    ref=json.loads((ROOT/'results/primary_match.json').read_text(encoding='utf-8'))['points']
    with ctx.workdps(72):
        for z in sorted(ref,key=float):
            a=analytic(z,30)
            g=exact_offset(float(z))
            err=max(float(abs(v-arb(ref[z][k]))) for v,k in zip(a,['A','logS','logS2']))
            dy=abs(g-float(a[-1]))
            print(z,float(a[-1]),dy,err,flush=True)
            rows.append(dict(z=z,values=[v.str(38) for v in a],delta_GL=dy,delta_old3=err))
            assert dy<1.e-8 and err<1.e-12
    (ROOT/'results/v20ab_offset.json').write_text(json.dumps(rows,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':check()
