"""Uncut C moment, extra open-angle quadrature abscissae for FAf."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(930)
from pathlib import Path
from fractions import Fraction
import numpy as np
import json,sys,time
ROOT=Path(__file__).resolve().parents[1]
work=ROOT/'build/v20cmna'

def normalized(x,y,z):
    """As in v20ninefa_middle.mapped. Divide by the full integer coefficient scale before float."""
    import v20ninefa_middle as M
    from flint import fmpq
    P=M.P
    a,b=z.numerator,z.denominator
    p,q=P.p,P.q
    C=b-a*p
    g=a*p*(1-p)
    R=b*(1-p)-p*C
    W=a*(p*C+R*q)
    u=y.n*(x.d//y.d)
    assert u*y.d==y.n*x.d
    X,n=P.integer(x.n)
    Y,m=P.integer(u)
    dp=max(int(X.degrees()[1]),int(Y.degrees()[1]))
    dq=max(int(X.degrees()[2]),int(Y.degrees()[2]))
    def sub(v):
        return P.pull(P.pull(v,1,g,C,dp),2,W,b*C,dq)
    r=sub(X)*C*m+sub(Y)*R*n
    v,deg=P.odds(r,False,z)
    scale,den=x.d.factor()
    t=P.xscale(z).denominator**deg[1]*n*m*b**dq*scale
    A=np.zeros(tuple(1+j for j in deg))
    for k,c in v.terms():A[k]=float(fmpq(c)/t)
    facts=[([[*map(int,k),float(u)]for k,u in h.terms()],int(j))for h,j in den]
    return A,(dp+dq+1,facts)
def file(z,k,what):
    return work/str(z)/f'{k}_{what}.json'
def calculated(z,k,what):
    d=file(z,k,what)
    return json.loads(d.read_text(encoding='utf8'))
def raw(z,k,what):
    f=file(z,k,what)
    if f.exists():return calculated(z,k,what)
    f.parent.mkdir(parents=True,exist_ok=True)
    t=time.monotonic()
    if what=='base':
        import v20na_ppsum as pp,v20napg_sum as pg
        import v20nasoft as so,v20nasoft_v as sv
        n,m,scale,S=[(14,17,3.8,22),(20,24,6.4,32),(26,30,10.,38),(32,36,15.,44)][k]
        if z in (.2,.8):n,m,scale,S=[(14,16,1.25,19),(23,26,1.65,32)][k]
        soft=so.evaluate(z,S,3)
        soft['PS']=sv.evaluate(z,S,3).tolist()
        P=pp.evaluate(z,m,scale=scale)['total']
        G=pg.evaluate(z,n,scale=scale,quad=False)['total']
        data=dict(PP=P,PG=G,S={r:soft[r]for r in ('PP','PS','SS')},order=[n,m,S],scale=scale)
        print('weighted PG PP S',z,k,np.array([G[-1],P[1][-1],-soft['PP'][1][-1]])*(6*z*(1-z)),flush=True)
    elif what=='pg':
        import v20napg_sum as pg
        n,m,scale=[(13,2,1.4),(17,2,1.6),(21,2,1.7),(25,2,2.0),(29,2,2.4)][k]
        G=pg.evaluate(z,n,scale=scale,power=m,quad=False)
        data=dict(PG=G['total'],order=n,scale=scale,power=m)
        print('weighted PG',z,k,np.array(G['total'])*(6*z*(1-z)),flush=True)
    elif what=='ps_alt':
        from v20na_refine import evaluate
        data=evaluate(z,10,12,12,14,qt=(-2,-1),lp=-4,low=.0032,high=.020,outer=15,op=1.3)
        print('alternate PS',z,k,np.array(data['finite'])*(6*z*(1-z)),flush=True)
    elif what=='ps':
        from v20na_refine import evaluate
        n=(4,6,8,10)[k]
        if z in (.2,.8):
            n=(7,10)[k]
            data=evaluate(z,n,n,n,n+2,outer=13+k,low=.0035,high=.036)
        else:data=evaluate(z,n,n,n,n+2,outer=10+k,low=.0035,high=.036)
        print('weighted PS',z,k,np.array(data['finite'])*(6*z*(1-z)),flush=True)
    elif what=='sec':
        import v20ninefa_nags as N,v20ninefa_middle as M
        n=((12,17)if z in (.2,.8)else (10,14,18,22))[k]
        def evaluate(gs,j):
            g=M.middle if not gs and j==2 else N.coeff
            return M.method(g)(gs,j,n,powers=(2,2,2,2),z=Fraction(str(z)))[1:]
        # These helpers normally use percent labels. Redirect each angle to
        # an isolated directory, then restore the imported module state.
        old=N.work,M.work,M.mapped
        try:
            N.table.cache_clear()
            M.compact.cache_clear()
            N.work=M.work=f.parent
            M.mapped=normalized
            c={name:sum(evaluate(gs,i)for i in range(3))for name,gs in [('GS',True),('SS',False)]}
        finally:
            N.work,M.work,M.mapped=old
            N.table.cache_clear()
            M.compact.cache_clear()
        print('weighted sec',z,k,np.array(list(c.values()))*(6*z*(1-z)),flush=True)
        data=dict(GS=c['GS'].tolist(),SS=c['SS'].tolist(),n=n)
    else:raise ValueError(what)
    data.update(z=z,k=k,seconds=time.monotonic()-t)
    f.write_text(json.dumps(data,allow_nan=False,default=float,indent=1)+'\n',encoding='utf8')
    print('done',z,k,what,round(data['seconds'],1),usage(),flush=True)
    return data
if __name__=='__main__':
    for k in map(int,sys.argv[2]):
        for z in map(float,sys.argv[3:]):
            for task in sys.argv[1].split(','):raw(z,k,task)

