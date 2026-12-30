"""Checks of the extra FFF-2*FAA source, without using the Euler reduction."""
from v20jric_r import *
import v20jpent_rpole as src0
from v20jpent_master import full0
from mpmath import mp
from math import prod

def primitive(bp,x,r,p,f,H):
    # Apply 1+4b+r*d_r to each primitive before evaluating at a rational point.
    y=1-x-r;v=1-x;q=1-p-f
    def val(t):return t.u(bp)/t.v(bp)
    aa=(p,q,f,x,y,r,v,1-y,1-r)
    def mono(pw):return prod(z**int(h)for z,h in zip(aa,pw))
    raw=sum(v0*sum(val(t)*mono(pw)for pw,t in full0(1,c).items())for c,v0 in (('FFF',1),('FAA',-2)))
    ans=Q(0)
    for (pw,h),t in src0.rprimitive().items():
        assert not pw[4] and not pw[7] and not pw[8]
        F=1+4*bp+pw[5]
        if h:F=F*H+4*bp*(1-H+r/(1-r))
        ans+=mono(pw)*val(t)*F
    assert ans==raw
    return str(raw)

def chart(bp,t,u,w,z,H):
    e=int(3*bp);assert e==3*bp
    def val(t):return t.u(bp)/t.v(bp)
    out=Q(0);original=Q(0)
    for w0,z0 in ((w,z),(1-w,1-z)):
        p=1-t;h=1-t*u
        q=t*(1-z0);f=t*z0
        x=p*w0/h;y=p*(1-w0)/h;r=t*(1-u)/h
        gram=(f*x-p*r-q*y)**2-4*p*q*r*y
        d2=4*u*(1-u)*w0*(1-w0);delta=d2-(z0-u-w0+2*u*w0)**2
        aa=(p,q,f,x,y,r,1-x,1-y,1-r,1/gram)
        orig=0
        for pw,nu,eta,A,k,v in src0.rpole(1):
            assert tuple(nu)==(1,0,0)and eta==0 and A==2
            orig+=prod(a**int(m)for a,m in zip(aa,pw))*val(v)*H**k
        original+=t*p/h**2*x*r*(x*r/q)**e*orig
        for ((j,data,x0,y0,v,f0,q0,g,nu,eta,A),k),cf in rawsource().items():
            q1=prod(a**m for a,m in zip((t,p,u,1-u,h),data))
            q1*=w0**(x0-g)*(1-w0)**(y0-g)*(h/p-w0)**v
            q1*=z0**f0*(1-z0)**q0*(-d2/(4*delta))**g
            out+=q1*((x*y/p,x*r/q,y*r/f)[j]**e)*(H-1)**k*val(cf)
    assert original==out,(bp,original,out)
    return str(out)
def check():
    mp.dps=52
    qs=[];chartvals=[];fvals=[]
    for t,u,w,z,e in ((Q(1,3),Q(2,5),Q(3,7),Q(4,9),2),(Q(6,11),Q(3,8),Q(5,9),Q(9,13),4)):
        for H in (Q(1),Q(11,7)):
            bp=Q(e,3)
            qs.append(primitive(bp,w*(1-t)/(1-t*u),t*(1-u)/(1-t*u),1-t,t*z,H))
            chartvals.append(chart(bp,t,u,w,z,H))
    for B in (mp.mpf('.137'),mp.mpf('.347')):
        for R0 in (mp.mpf('.09'),mp.mpf('.57'),mp.mpf('.96')):
            h=mp.hyp2f1(1,4*B,1+4*B,R0)
            v=(1-h)/(4*B*R0)
            direct=mp.quad(lambda x:x**(4*B)/(R0*x-1),[0,1])
            assert abs(v-direct)<mp.mpf('1e-48')
            fvals.append([str(z)for z in (B,R0,v,direct,abs(v-direct))])
    data=dict(primitive=qs,chart=chartvals,quadrature=fvals)
    (results/'v20jric_rpole_check.json').write_text(json.dumps(data,indent=1)+'\n',encoding='utf8')
    print('primitive, chart and direct integration passed',flush=True)
if __name__=='__main__':check()
