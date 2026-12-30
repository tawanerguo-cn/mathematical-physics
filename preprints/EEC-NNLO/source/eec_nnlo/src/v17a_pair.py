"""Use archived seven callbacks at both auxiliary directions.
Sample Poisson-conjugate and flat spectator angles as a pair."""
from v16a_raw import rr,tempfile,np
def run(power=18,count=18):
    driver,work=rr.DRIVER,rr.WORK
    with tempfile.TemporaryDirectory() as d:
        rr.WORK=work.__class__(d)
        rr.DRIVER=driver.replace('do k=1,2','do k=2,2').replace('xi=x(1,i)','xi=0.5d0').replace('*si*xi*(1-fk)','*si*xi*xi*(1-fk)')
        rr.DRIVER=rr.DRIVER.replace('dimension q(4,6),','dimension other(2),q(4,6),').replace('              call value(q,r,ans)','''              cp=cos(pi*x(1,i))
              gg=2*dot(s,q(:,1))/xi
              rh=min(si*h,si*(1-h),gg)
              aa=xm*r(6)
              bb=xn*r(5)
              ge=2*sqrt(aa*bb)
              df=2/(xi*htot)
              un=df*(aa+bb-ge*cp)
              po=df*(aa-bb)**2/(aa+bb+ge*cp)
              ua=log((2*(xm+xn)/xi)+un)
              pb=log((2*(xm+xn)/xi)+po)
              call value(q,r,ans)
              q(:,6)=q(:,6-ip)
              call value(q,r,other)
              ans=(ans*(ua+pb)+other*(ua-pb))/2''')
        try:return rr.run(power,count)
        finally:rr.DRIVER=driver;rr.WORK=work
if __name__=='__main__':
    obj=run()
    (rr.ROOT/'results/v17a_pair.json').write_text(rr.json.dumps(obj,indent=1)+'\n')
