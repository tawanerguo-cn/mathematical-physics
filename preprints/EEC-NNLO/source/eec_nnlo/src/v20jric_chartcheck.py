"""Independent rational checks including detector labels, changed orientation, Gram and Jacobian."""
from v20jric_extra import *
from math import prod

def check(t,u,w,z,e,c,E):
    # b=e/3 makes the measured power (-3b) integral. Average over the two
    # orientations of (0,1) with the *same* detector label before changing it.
    bp=Q(e,3)
    def val(v):return v.u(bp)/v.v(bp)
    diffs=defaultdict(Q)
    T=records(c,E);count=0
    for w0,z0 in ((w,z),(1-w,1-z)):
        h=1-t*u;p=1-t
        q=t*(1-z0);f=t*z0
        x=p*w0/h;y=p*(1-w0)/h;r=t*(1-u)/h
        gram=(f*x-p*r-q*y)**2-4*p*q*r*y
        d2=4*u*(1-u)*w0*(1-w0)
        delta=d2-(z0-u-w0+2*u*w0)**2
        assert delta>0 and gram==-(p*t/h)**2*delta
        a=(p,q,f,x,y,r,1-x,1-y,1-r,1/gram)
        pair=(x*y,x*r,y*r)
        obs=tuple((s0/g)**e for s0,g in zip(pair,(p,q,f)))
        for det in range(3):
            j=2-det
            phase=p*t/h**2*pair[j]*obs[j]
            for pw,nu,eta,A,v in fullterms(c,E,1,det):
                diffs[nu,eta,A]+=phase*prod(b0**int(n)for b0,n in zip(a,pw))*val(v)
                count+=1
        for (j,data,x0,y0,v,f0,q0,g,nu,eta,A),k in T.items():
            y1=prod(b0**n for b0,n in zip((t,p,u,1-u,h),data))
            y1*=w0**(x0-g)*(1-w0)**(y0-g)*(h/p-w0)**v
            y1*=z0**f0*(1-z0)**q0*(-d2/(4*delta))**g
            diffs[nu,eta,A]-=obs[j]*y1*val(k)
    assert not any(diffs.values()),(c,E,e,diffs)
    return dict(color=c,E=E,b=str(bp),raw_terms=count//2,chart_terms=len(T),coefficients=len(diffs))

def run():
    output=[]
    for point in ((Q(1,3),Q(2,5),Q(3,7),Q(4,9),2),(Q(6,11),Q(3,8),Q(5,9),Q(9,13),4)):
        for c,E in families():
            if not any(primitive(c,E,j)[1]for j in range(3)):continue
            output.append(check(*point,c,E))
    print(len(output),sum(t['coefficients']for t in output),flush=True)
    (results/'v20jric_chartcheck.json').write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
