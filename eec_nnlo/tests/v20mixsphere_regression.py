"""Finite identities and branch checks, independent of the raw EEC spectrum."""
from v20mixsphere import *
from v20mixsphere_edge import edge
from v20mixface import read

def anchored_grid(n):
    x=np.r_[0.,legendre(n)[:,0]]
    worst=0.
    for a,b in [(1,1),(2,1),(1,.5)]:
        W=anchored(n,a,b)
        for m in range(n+1):
            f=np.zeros(5)
            if m==0:f[0]=1/b
            else:f[1:]=[a*(-a)**j/(b*m**(j+1))for j in range(4)]
            worst=max(worst,float(np.max(abs(x**m@W-f))))
    return worst
def run():
    edges=read('v20mixsphere_edge')
    edge_error=max(d['difference'] for d in edges)
    assert edge_error<1e-11
    anch=anchored_grid(14)
    assert anch<1e-9
    f=read('v20mixface')
    h=max(float(np.max(abs(np.array(p['difference'])/(1+abs(np.array(p['poles'])))))) for p in f['high'].values())
    assert h<1e-5
    scat=max(float(np.max(abs(np.array(r['delta']))/np.array(r['se'])))for r in f['points'])
    assert scat<4
    z,Z,u=examples()[2]
    a=arg(z,Z,u)
    q=[]
    for pure in [False,True]:
        pred=edge(a,pure=pure)
        mat=integral(a,17,34,method=1,pure=pure)
        ext=integral(a,9,16,method=1,pure=pure,long=True)
        d=integral(a,9,16,method=1,pure=pure)
        cmp=np.max(abs(ext-d)/(1+abs(ext)))
        pol=np.max(abs(mat[:,:2]-pred)/(1+abs(pred)))
        t=moments(a,18,36,pure=pure,mult=2)
        first=t.sum(0)[:2]
        ref=np.array([mat[:,0].sum(),mat[:,1:].sum()])
        diff=np.max(abs(first-ref)/(1+abs(ref)))
        print('proj',pure,cmp,pol,diff,flush=True)
        assert cmp<1e-10 and pol<1e-8 and diff<1e-4
        q.append(dict(pure=pure,double_extended=cmp,edge=pol,mellin=diff))
    return dict(edge_error=edge_error,anchored=anch,high=h,face_scatter=scat,angular=q)
if __name__=='__main__':
    out=run()
    (ROOT/'results/v20mixsphere_regression.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
