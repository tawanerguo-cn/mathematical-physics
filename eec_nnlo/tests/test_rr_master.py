from pathlib import Path
import mpmath as m,json
R=Path(__file__).resolve().parents[1]/'results'
def at(e,z):
    h=3-2*e;A=2*h
    pref=z**(1-e)*(1-z)**(-e)*m.beta(-2*e,-e)*(-2*(1-2*e)/e)*m.beta(h,h)
    total=0
    # Integrate the convolution in m using the exact beta moment of each u^i (1-u)^j.
    d=[m.rf(h,k)**2/(m.rf(A,k)*m.factorial(k)) for k in range(70)]
    for k in range(70):
        # here n+i=k ; remaining power l=k_total-k
        total+=z**k*sum(d[n]*m.rf(1+e,k-n)/m.factorial(k-n)*
              m.factorial(k-n)/m.rf(2+e,k-n)*m.hyp2f1(1,k-n+1,k-n+2+e,z)
              for n in range(k+1))*m.beta(A+k,1-2*e)
    return pref*(e/(1+e)*total+m.gamma(1+e)*m.gamma(1-e)*z**(-1-e)*(1-z)**e*
                 m.beta(A,-3*e)*m.hyp2f1(h,h,A-3*e,z))
def run():
    m.mp.dps=65
    z=m.mpf('.25');eps=m.mpf('1e-12')
    p=json.loads((R/'rr_master.json').read_text())['0.25']['eps_m3_to_zero']
    vals=[at(k*eps,z)*(k*eps)**3 for k in (-2,-1,1,2)]
    V=m.matrix([[k**j for j in range(4)]for k in (-2,-1,1,2)])
    fit=m.lu_solve(V,m.matrix(vals))
    test=[float(fit[k]/eps**k)-a for k,a in enumerate(p)]
    assert max(map(abs,test))<5e-12,test
    print(test)
    (R/'rr_master_check.json').write_text(json.dumps(dict(point=0.25,epsilon=str(eps),dps=m.mp.dps,errors=test)))
if __name__=='__main__':run()
