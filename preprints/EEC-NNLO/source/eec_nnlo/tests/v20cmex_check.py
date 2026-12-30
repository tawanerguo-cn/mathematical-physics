"""Absolute checks of the lower moments, transport and published covariance."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
    assert guard.keep
from v20cmex import ct,os,np,ib,old,it,raw,WORK,RESULTS,read,save,qmc
from v20cmex_shift import shift,colours,olddata,ANGLES
from v20cmex_transfer import exact3
from mpmath import mp


def err(a,b):
    return float(np.max(abs(a-b)/(1+abs(a)+abs(b))))


def four(u):
    x=np.ascontiguousarray(u)
    values=np.empty((len(x),5))
    dll=ct.CDLL(str(WORK/('v20cmex1.dll'if os.name=='nt'else'v20cmex1.so')))
    f=dll.cmex_four
    f.restype=None
    f.argtypes=[ct.c_int,ct.c_void_p,ct.c_void_p]
    f(len(x),x.ctypes.data,values.ctypes.data)
    ref=read(RESULTS/'v20cmex_transfer_32_17_4.json')
    target=np.array([1/12]+ref['four'])
    mean=values.mean(0)
    assert np.max(abs(target-mean)/(abs(target)+1.e-5))<.005
    return dict(sample=mean.tolist(),reference=target.tolist(),columns=['volume','B','L_pair','L_all','L_same'])


def lower_test():
    with mp.workdps(37):
        def h(H):return -12*H*(1+(1+H)*mp.log(H)/(1-H))
        ref=exact3()
        integral=[mp.quad(lambda H:h(H)*mp.log(H)**k,[0,1])for k in range(2)]
        delta=max(abs(a-b)for a,b in zip(ref,integral))
        for H in map(mp.mpf,['.08','.3','.5','.8','.97']):
            def integrand(A):
                B=1-H-A
                return 6*H*(2*H+A*A+B*B)/((1-H)*(H+A)*(H+B))
            delta=max(delta,abs(mp.quad(integrand,[0,1-H])-h(H)))
        assert delta<mp.mpf('1e-30')
        ss=mp.nsum(lambda k:15*(k+1)/((k+3)**2*(k+4)*(k+5)*(k+6)*(k+7)),[0,mp.inf])
        target=mp.mpf(1187)/576-5*mp.pi**2/24
        assert abs(ss-target)<mp.mpf('1e-30')
        return dict(tree_max_absolute=float(delta),five_body_C_volume_series=float(ss))


def api(x):
    maximum=0.;precision=0.
    for z in [.01,.25,.5,.75,.99]:
        y,w=old.chart(x)
        v=ib.evaluate_legacy(y,z,True,140)
        new=ib.evaluate(y,z,True,140)
        d=shift(y,z,140,1)
        assert np.array_equal(v,ib.evaluate(y,z,True,140,legacy=True))
        assert np.array_equal(d,shift(y,z,136,1))
        target=v.copy()
        target[:,2:4]-=d[:,:2]
        target[:,4]-=d[:,2]
        assert np.array_equal(target,new)
        r=old.local(x,z,wide=True)
        u=old.local(x,z,wide=True,legacy=True)
        maximum=max(maximum,err(r,u+w[:,None]*colours(d)))
        precision=max(precision,err(d,shift(y,z,140,2)))
    assert maximum<5.e-10 and precision<5.e-9,(maximum,precision)
    for z,mode in [(-1,140),(.25,648)]:
        assert np.array_equal(ib.evaluate(x,z,True,mode),ib.evaluate_legacy(x,z,True,mode))
    return dict(fixed_angle_shift_max_scaled=maximum,long_double_quad_shift_max_scaled=precision)


def covariance():
    nine=read(RESULTS/'v20cmex_nine.json')
    legacy,M=olddata()
    raw=read(RESULTS/nine['source'])
    q=colours(np.array([v['prefix'][-1]for v in raw['replicas']]))[:,:-1]
    c=M+np.cov(q.reshape(len(q),27).T)/len(q)
    assert np.allclose(c,nine['covariance'])
    cmin=np.linalg.eigvalsh(c)[0]
    assert cmin>-1.e-9
    unique=np.kron(np.eye(9),[[1,2,4]])
    assert np.max(abs(unique@c))<1.e-8
    t=[]
    for i,z in enumerate(ANGLES):
        r=nine['points'][str(z)]
        t.extend(r['total'])
        assert np.allclose(q[:,i].mean(0)+legacy[str(z)]['total'],r['total'])
        assert np.allclose(c[3*i:3*i+3,3*i:3*i+3],r['covariance'])
    assert np.max(abs(unique@t))<1.e-9
    return dict(null_color_cov_max=float(np.max(abs(unique@c))),null_color_total_max=float(np.max(abs(unique@t))),
                min_eigenvalue=float(cmin))


def main():
    u=qmc.Sobol(8,scramble=True,seed=617,bits=45).random_base2(18)
    a=ib.evaluate(u[:500],-1,True,12)[:,:5]
    b=raw(u[:500],12,1)[:,3:8]
    assert err(a,b)<2.e-9
    report=dict(direct_C_scaled=err(a,b),direct_four=four(u),analytic=lower_test(),
                default_api=api(.05+.90*u[:64]),published=covariance())
    print(report)
    save(RESULTS/'v20cmex_check.json',report)


if __name__=='__main__':main()
