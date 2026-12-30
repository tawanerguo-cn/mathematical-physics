"""Compare alternate weights and radial moments, including two genuine angular poles."""
from v20mixsphere_check import check
from v20mixsphere import *
def polycheck(n=14):
    T=legendre(n)[:,0]
    errs=[]
    for a,b in [(2,1),(1,1),(1,.5)]:
        W=mellin(n,a,b)
        for k in range(n):
            E=np.zeros(5)
            if k:E[1:]=[a*(-a)**j/(k**(1+j)*b)for j in range(4)]
            else:E[0]=1/b
            errs.append(float(np.max(abs(T**k@W-E))))
    return max(errs)
def run(edge=False):
    e=polycheck();print('moments max error',e,flush=True)
    assert e<1e-9
    tab=[]
    for j,(z,Z,u) in enumerate(examples()):
        a=arg(z,Z,u);control=check(a,True)
        for pure in [False,True]:
            obj=dict(z=z,Z=Z,u=u,pure=pure,rows=[],primary_error=control)
            for n,method,d in [[6,1,1],[10,1,2],[16,1,3],[21,0,3],[26,1,4]]:
                tm=time.perf_counter()
                t=moments(a,n,2*n,pure=pure,method=method,mult=d,edge=edge)
                sec=time.perf_counter()-tm
                obj['rows'].append(dict(n=n,m=n*2,mult=d,method=method,
                        rows=t.tolist(),sum=t.sum(0).tolist(),seconds=sec))
                print('M',Z,pure,n,method,t.sum(0),flush=True)
            f=integral(a,23,46,pure=pure).sum(0)
            obj['direct']=[f[0],f[1]+f[2]]
            tab.append(obj)
    return dict(poly=e,records=tab)
if __name__=='__main__':
    import sys
    anchored_mode='--anchored' in sys.argv
    out=run(anchored_mode)
    name='v20mixsphere_anchored'if anchored_mode else 'v20mixsphere_moments'
    (ROOT/f'results/{name}.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n',encoding='utf8')
