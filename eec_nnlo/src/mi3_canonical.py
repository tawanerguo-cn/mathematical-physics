"""Factorized rational map to a normalized epsilon-form. All matrices independently checked."""
import sympy as s
from mi3_de import e,z,shift,op,fact,mp,ROOT,json,Y

def run():
    mp.mp.dps=60
    R0=s.Matrix([[0,1],[0,6]]);R1=s.Matrix([[0,0],[-4,-2]])
    diag=s.diag(1,e)
    a,b=-2*e,1-4*e
    assert (diag.inv()*op(a,b)*diag-e*(R0+z/(z-1)*R1)).applyfunc(s.cancel)==s.zeros(2)
    def fmt(m):return [[str(u) for u in row] for row in m.tolist()]
    basis=dict(variables='e=epsilon',initial=['1','0'],R0=fmt(R0),R1=fmt(R1),
               equation='dF=e*(R0*dlog(z)+R1*dlog(1-z))*F',
               gauss_basis='Y0 = beta(-2*e,1-4*e) * T8 * ... * T1 * diag(1,e) * F',
               factors=[])
    T=[]
    for i in range(8):
        up=i>=6
        if not up:
            c,d=a,b+1
            t=fact(shift(c,d,False).inv())
        else:
            c,d=a+1,b-1
            t=shift(a,b,True)
        assert (op(c,d)*t-z*t.diff(z)-t*op(a,b)).applyfunc(s.cancel)==s.zeros(2)
        T.append(s.lambdify((z,e),t,modules='mpmath'))
        basis['factors'].append(dict(step=i+1,to=[str(c),str(d)],T=fmt(t)))
        a,b=c,d
    assert (a,b)==(2-2*e,5-4*e)
    res=[]
    for u,v in [('.29','-.27'),('.83','-.41'),('.94','.016')]:
        x,y=map(mp.mpf,(u,v))
        val=Y(-2*y,1-4*y,x)
        ref=Y(2-2*y,5-4*y,x)
        for f in T:val=f(x,y)*val
        res.append(mp.norm(val-ref)/mp.norm(ref))
    assert max(res)<mp.mpf('1e-44')
    basis['max_error']=mp.nstr(max(res),8)
    print('epsilon form and 8 rational transformations OK',basis['max_error'])
    (ROOT/'results/mi3_canonical.json').write_text(json.dumps(basis,indent=2)+'\n')
if __name__=='__main__':run()
