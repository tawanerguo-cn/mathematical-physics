"""Residue, angular cancellation and joint-ray tests for the A5 estimator."""
from v7a_scan import ROOT, WORK, ct, np
from v5ad_limits import mp, make, rotate
import json
def proof():
    from v6ds import a40,H,v
    import sympy as s
    a,b,c,x,d,h,t=s.symbols('a b c x d h t',positive=True)
    # Coefficient of h^-2 at fixed longitudinal mismatch d. The regular
    # powers of h are analytic in d, including the coefficient of h^-1.
    p=[a,b*x,b*(1-x),c*x+d,c*(1-x)-d]
    w=a40(*map(H,p),v.W(1,1))
    assert w.k==-2
    lead=2*d**2*(a+b+c)/c**2
    assert s.cancel(w.c-lead)==0
    rad=4*x*(1-x)*a*c/b
    lam=2*rad*(a+b+c)/c**2
    coeff=4*x*(1-x)*a*(a+b+c)/(b*c)
    assert s.cancel(lam*(1+t)/2-coeff*(1+t))==0
    # In the three-body limit W=sum s_ij(1-z_ij).
    W=sum(u*(1-(a+b+c)*u/((u+y)*(u+z))) for u,y,z in ((a,b,c),(b,c,a),(c,a,b)))
    exact=2*a*b*c*(a+b+c)/((a+b)*(a+c)*(b+c))
    assert s.cancel(W-exact)==0
    weighted=8*a*a*x*(1-x)*(a+b+c)**2/((a+b)*(a+c)*(b+c))
    assert s.cancel(W*coeff-weighted)==0
    return dict(h_order=w.k,h_residue=str(lead),harmonic=str(coeff),weighted=str(weighted),residuals=[0]*4)
def rays():
    mp.dps=60
    lib=ct.CDLL(str(WORK/'a16.so'))
    def value(q):
        p=np.asarray([[str(x) for x in (*z,e)] for z,e in q],np.longdouble)
        y=np.zeros(8,np.longdouble)
        lib.probe(ct.c_void_p(p.ctypes.data),ct.c_void_p(y.ctypes.data))
        return y
    out={}
    for soft,legs in [([3],[4,5]),([5],[3,4]),([5],[4,3]),([3],[5,4]),([3,4],[]),([3,5],[]),([4,5],[]),([],[3,4])]:
        rows=[]
        for k in range(2,7):
            t=mp.mpf(10)**(-k)
            p=make(5,[legs],soft,t)
            ps=[p,rotate(p,legs)] if legs else [p]
            a,b,c,d,e,f,g,h=np.mean([value(q) for q in ps],axis=0)
            rows.append([k,float(a/b),float((a+f)/b),float((a+c)/b),float(h)])
        key=('S'+''.join(map(str,soft)) if soft else '')+('C'+''.join(map(str,legs)) if legs else '')
        out[key]=rows
        if soft and legs:
            assert abs(rows[-1][1])>1.e-4
            assert max(abs(r[2]) for r in rows[-2:])<5.e-7
        elif soft:
            assert abs(rows[-1][2])<5.e-6
    return out
def main():
    item=dict(proof=proof(),columns=['minus_log10_lambda','uncompensated','compensated','without_support','accepted'],rays=rays())
    (ROOT/'results/v7a_proof.json').write_text(json.dumps(item,indent=1)+'\n')
    print(item['proof'])
    for n,r in item['rays'].items():print(n,r[-1])
if __name__=='__main__':main()
