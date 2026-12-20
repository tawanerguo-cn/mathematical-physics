"""Independent event level check of the finite ten-edge versus first energy change.
Uniform soft axis. Explicit spectator azimuth with reflection pair. Raw eikonals."""
from v15a_raw import rr,tempfile,np,ct
from scipy.stats import qmc
def run(power=17,count=16):
    driver,work=rr.DRIVER,rr.WORK
    with tempfile.TemporaryDirectory() as d:
        rr.WORK=work.__class__(d)
        rr.DRIVER=driver.replace('do k=1,2','do k=2,2').replace('xi=x(1,i)','xi=0.5d0').replace('*si*xi*(1-fk)','*si*xi*xi*(1-fk)')
        rr.DRIVER=rr.DRIVER.replace('dimension q(4,6),','dimension et(4),q(4,6),').replace('              call value(q,r,ans)','''              et=(htot*q(:,1)-2*xn*q(:,4)-2*xm*q(:,5))
     .           /(2*sqrt(xm*xn*htot))
              cp=cos(pi*x(1,i))
              et=et*cp
              gg=2*dot(s,q(:,1))/xi
              rh=min(si*h,si*(1-h),gg)
              q(:,6)=(r(6)*q(:,4)+r(5)*q(:,5))/htot
     .             +sqrt(r(5)*r(6)/htot)*et
              rl=2*dot(q(:,6),q(:,1))/xi
              call value(q,r,ans)
              ans=ans*log(min(rh,rl))''')
        # Reflection average of L at fixed L.J, L.m, L.n. Each term depending
        # on L is linear in L/(L.J). The omitted transverse component normal
        # to the m,J plane in the P frame is odd under that reflection.
        try:
            lib=rr.kernel()
            rows=[]
            for seed in range(16200,16200+count):
                gen=qmc.Sobol(7,bits=52,seed=seed)
                total=np.zeros(2);mx=np.zeros(2)
                for _ in range(2**max(0,power-14)):
                    x=gen.random(2**min(power,14)).astype(np.longdouble)
                    out=np.zeros((len(x),2),dtype=np.longdouble)
                    lib(ct.byref(ct.c_int(len(x))),ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data))
                    assert np.isfinite(out).all()
                    total+=out.sum(0)/2**power
                    mx=np.maximum(mx,np.abs(out).max(0)/2**power)
                print(seed,total,mx,flush=True)
                rows.append(total)
            v=np.array(rows);v=np.column_stack([v,72*v[:,0]+8*v[:,1]])
            return dict(power=power,first_seed=16200,rows=v.tolist(),mean=v.mean(0).tolist(),se=(v.std(0,ddof=1)/np.sqrt(count)).tolist())
        finally:rr.DRIVER=driver;rr.WORK=work
if __name__=='__main__':
    obj=run(18,24)
    (rr.ROOT/'results/v16a_raw.json').write_text(rr.json.dumps(obj,indent=1)+'\n')
    print(obj['mean'],obj['se'])
