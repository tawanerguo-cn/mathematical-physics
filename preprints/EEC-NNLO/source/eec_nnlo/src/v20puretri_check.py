"""Check the full two-fraction integral at finite regulator, without Euler reduction."""
from flint import arb,ctx
from v20puretri import ROOT,values
import json


def nodes(step,limit):
    step=arb(str(step))
    for j in range(-limit,limit+1):
        x=j*step
        p=arb.pi()*x.sinh()
        q=p.exp()
        yield q/(1+q),1/(1+q),step*arb.pi()*x.cosh()*q/(1+q)**2


def angular(t,u,n):
    # Keep both gluon orderings and the original Gauss parameters.
    R=t*u
    h=1-R
    L=(1-u)/h
    M=(1-t)/h
    y=t*L
    z=u*M
    x=L*(1-t)
    C=x*(1+x*x)
    A=(x*L+M**3)*L/2
    B=(x*M+L**3)*M/2
    D=-y*z*(L**2+M**2)*(1+n)/(2*(1+2*n))
    return h**(1-2*n)*sum(w*R.hypgeom_2f1(1-n-i,1-n,1,ab=True)
                            for i,w in enumerate((C,A+B,D)))/((1-t)*(1-u))


def scaled(n,step=.14,limit=23):
    # Duffy triangulation t=1-p, u=1-p q. Return n^4 times the full moment.
    grid=list(nodes(step,limit))
    total=arb(0)
    for p,t,dp in grid:
        r=arb(0)
        for q,qm,dq in grid:
            u=t+p*qm
            sub=angular(t,u,n)-4+4*(t+u)-2*(t*t+u*u)
            r+=dq*sub*(t*u)**(n-1)
        total+=2*p*dp*r
    return (4+2*n*(-4/(1+n)+2/(2+n))+n**2*total)*(1+n).gamma()**2/(2*(1+2*n).gamma())


def recover(step,limit,delta='1e-9'):
    from flint import arb_mat
    pts=[arb(delta)*i for i in range(1,7)]
    samples=[scaled(n,step,limit) for n in pts]
    assert all(y.is_finite()for y in samples)
    V=arb_mat([[n**j for j in range(len(pts))]for n in pts])
    C=V.solve(arb_mat([[y]for y in samples]))
    pred=[arb(str(a.evalf(85)))for a in values()]
    err=[abs(C[i,0]-v)for i,v in enumerate(pred)]
    out=dict(step=step,limit=limit,delta=delta,
             samples=[y.mid().str(65,radius=False)for y in samples],
             recovered=[C[i,0].mid().str(32,radius=False)for i in range(5)],
             absdiff=[e.upper().str(6,radius=False)for e in err])
    print(out['recovered'],out['absdiff'],flush=True)
    assert max(err)<arb('1e-10')
    return out


def run():
    with ctx.workdps(115):
        rec=dict(grids=[])
        for step,n in ((.13,29),(.105,36)):
            rec['grids'].append(recover(step,n))
        (ROOT/'results/v20puretri_check.json').write_text(json.dumps(rec,indent=2)+'\n',encoding='utf8')


if __name__=='__main__':
    run()
