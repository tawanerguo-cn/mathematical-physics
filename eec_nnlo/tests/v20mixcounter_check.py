"""Independent checks of the analytic AP rescaling and full disk insertion."""
from v20mixcounter import *
from v20mixO import solveO,J
def disk(nu,N=32768):
    # Angular mean of Re exp(i arg w) times normalized fractional powers.
    # Holomorphic bases (1+chi)^A (1-chi)^B and their antiholomorphic partners.
    def coeff(A,B):
        a=np.empty(N+1,dtype=np.longdouble)
        a[0],a[1]=1,A-B
        for j in range(1,N):
            a[j+1]=((A-B)*a[j]+(j-1-A-B)*a[j-1])/(j+1)
        return a
    b=np.longdouble(nu)
    c=coeff(1+b,-1-3*b)*coeff(b-1,1-3*b)*b/(np.arange(N+1)+b)
    c[-3:]*=np.array([.875,.5,.125])
    return float(c.sum())
def C(nu):
    g=lambda a:mp.gamma(1+a*nu)
    return mp.power(16,-nu)*g(.5)*g(1)*g(-1.5)/(g(-.5)*g(-1)*g(1.5))
def checks():
    with mp.workdps(34):
        rows=[]
        for R in map(mp.mpf,['.03','.75','1','13']):
            k=mp.polylog(3,-R)
            F=mp.quad(lambda x:(1+x*x)/(1-x)*(mp.polylog(3,-R/x)-k),[0,.5,1])
            H=mp.quad(lambda x:mp.log(1/x)*mp.log(1+x*R)**2/(2*x),[0,.5,1])
            row=dict(R=float(R),shift_error=float(F-shift(R)),li31_error=float(H-li31(R)))
            rows.append(row)
        I=mp.quad(lambda x:(1+x*x)/(1-x)*mp.polylog(3,-(1-x)/x),[0,.5,1])
        dI=I+6*mp.zeta(4)-3*mp.zeta(3)+mp.zeta(2)/2

        assert max(max(abs(r['shift_error']),abs(r['li31_error'])) for r in rows)<1e-28
        assert abs(dI)<1e-30
        angles=[]
        for v in [.025,.067,.11]:
            ref=float(C(mp.mpf(v)))
            err=[float(disk(v,n)-ref)for n in [4096,32768]]
            angles.append(dict(nu=v,reference=ref,delta=err))
            assert abs(err[-1])<1e-7
    return dict(AP=rows,delta_joint=float(dI),disk=angles)
if __name__=='__main__':
    out=checks();print(out,flush=True)
    (ROOT/'results/v20mixcounter_check.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
