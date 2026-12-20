"""Independent PP mass subtraction in the original phase-space coordinates."""
import json, pathlib, time
import mpmath as mp
import ibp_pp
GRID=('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99')
def direct(z):
    z=mp.mpf(z)
    def weight(x,i):
        v=1-x
        d=1-z*x
        w=v/d
        tau=1-z
        a=x**3*w**3/d*tau/v**2
        b=x**3*w**3/d*z/(v*(tau*x/d))
        f=a+b
        if i==0:
            return f
        c=v/(tau*x)
        if c<mp.mpf('0.02'):
            r0=mp.hyper([1,1],[5],-c)/4
            r1=-mp.mpf(25)/48
            if i==2:
                # Sum Beta(1+k,4) * (H_k-H_{k+4}) * (-c)^k
                p=mp.mpf('0.25')
                for k in range(1,mp.mp.dps+5):
                    p*=-c*k/(k+4)
                    r1-=p*sum(mp.mpf(1)/(j+k) for j in range(1,5))
                    if abs(p)<mp.eps: break
        else:
            u=mp.log1p(c)/c
            t=mp.polylog(2,-c)/c if i==2 else 0
            r0,r1=u,t
            for j,co in enumerate([-3,3,-1],1):
                u=(mp.mpf(1)/j-u)/c
                t=(-mp.mpf(1)/j**2-t)/c
                r0+=co*u
                r1+=co*t
        g0=-mp.mpf(11)/6*f+b*(v-c)*r0
        L=mp.log(v)
        if i==1:
            return -L*f-g0
        g1=mp.mpf(85)/36*f+b*(v-c)*r1
        return L**2/2*f+L*g0+g1
    return tuple(mp.quad(lambda x:weight(x,i),[0,mp.mpf('0.5'),1]) for i in range(3))

def compare(z):
    a=ibp_pp.coefficients(z)
    q=direct(z)
    b=mp.mpf(2)/3
    other=(*q,-b*(q[1]+mp.mpf(5)/3*q[0]), b*b*((mp.mpf(25)/9-mp.pi**2/3)*q[0]+mp.mpf(10)/3*q[1]+2*q[2]))
    return {k:{'exact':str(v),'independent_subtracted':str(u),'abs_dev':str(abs(v-u))} for k,v,u in zip(ibp_pp.KEYS,a,other)}

if __name__=='__main__':
    mp.mp.dps=42
    start=time.time()
    rows={}
    for z in GRID:
        row=compare(z)
        rows[z]=row
        print(z,row['C_pp'],flush=True)
    report={'dps':mp.mp.dps,'normalization':'Born, a=alpha_s/(2pi), stripped PP only','rows':rows}
    (ibp_pp.OUT/'ibp_check.json').write_text(json.dumps(report,indent=2)+'\n')
    print('elapsed seconds',time.time()-start)
