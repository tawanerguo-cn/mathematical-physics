"""Exact curvature, phase-space Jacobian, CDR traces and transport test."""
import sympy as s
import v7ward as v
from scipy.integrate import solve_ivp
import numpy as np

def test():
    X,Y,r,lam,c=s.symbols('X Y r lam c')
    U,V=v.connection([X,Y],[r,r,-1],lam,c,exact=True)
    # Regular singular dlog form, constant residues at X=0,1,Y.
    def residue(M,t,p):return M.applyfunc(lambda w:s.cancel(s.cancel((t-p)*w).subs(t,p)))
    def zero(M):return all(s.cancel(w)==0 for w in M)
    for mat,t,q in [(U,X,Y),(V,Y,X)]:
        R=s.zeros(*mat.shape)
        for p in (0,1,q):
            d=residue(mat,t,p)
            assert not set([X,Y]) & d.free_symbols
            R+=d/(t-p)
        assert zero(mat-R)
    import v7ward_z as z
    rz=z.residues([r,r,-1],lam,c)
    for mat,bmat in [(U,rz[0,1]/X+rz[1,1]/(X-1)+rz[1,2]/(X-Y)),
                     (V,rz[0,2]/Y+rz[2,2]/(Y-1)+rz[1,2]/(Y-X))]:
        assert zero(mat-s.Matrix(bmat.tolist()))
    # Generic flatness tested after dlog decomposition.
    assert zero(U.diff(Y)-V.diff(X)+U*V-V*U)
    # Transport from a convergent series; do not cross X=Y.
    x0=np.array([.12,.31]);x1=np.array([.4,.71]);dx=x1-x0
    args=[[-3.25,-3.25,-1],6.75,4.5]
    sol=solve_ivp(lambda t,y:np.tensordot(dx,v.connection(x0+t*dx,*args),axes=1)@y,
                  (0.,1.),v.series(x0,*args),method='DOP853',atol=1.e-14,rtol=1.e-13)
    assert sol.success
    err=np.max(np.abs(sol.y[:,-1]-v.series(x1,*args)))
    print('transport residual',err)
    assert err<5e-12
    data=v.json.loads((v.ROOT/'results/v7ward.json').read_text())
    now=v.twenty(*data['params'])
    assert len(now)==20
    rel=lambda d:max(abs(t-d[k])/(1+abs(t)) for k,t in now.items())
    print('trace comparison',list(map(rel,data['old_trace'])))
    assert rel(data['angular_IBP'])<1.e-11
    assert rel(data['old_trace'][-1])<1.e-7
    args=z.example(6.23)
    C,D=[np.asarray(x,dtype=float) for x in z.system(*args)]
    assert C.shape==D.shape==(72,72)
    coeff,r=z.integrate(*args,N=96,n=90,initial_order=6)
    assert r<1.e-10
    ref=v.json.loads((v.ROOT/'results/v7ward_z.json').read_text())['comparisons']
    for row in ref:
        w=row['z']
        if w<=.5:
            cur=np.polynomial.polynomial.polyval(w,coeff[:,3])
            assert abs(cur/row['trace_free_scalar']-1)<1.e-7
    assert abs(z.check_direct(6.23,.5,18)/ref[4]['trace_free_scalar']-1)<1.e-8
    from v7ward_local import local,GRID
    C=v.json.loads((v.ROOT/'results/v7ward_laurent.json').read_text())
    for key in GRID:
        row=C['fine']['laurent'][key]
        assert max(abs(float(row[str(i)])) for i in (-4,-3))<1.e-26
        assert abs(float(C['independent_pole'][key])/float(row['-2'])-1)<1.e-14
        assert max(abs(local(float(key),96)/[float(row[str(i)]) for i in (-2,-1,0)]-1))<1.e-10
    print('v7ward OK')
if __name__=='__main__':test()
