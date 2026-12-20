"""Direct RR test. Compare putting j at the isotropic angle with original DAK.
Extract actual wtsoft expressions from the pinned source. No expansion in the
DAK tilt, density formula or p,H integration tables enter this test.
"""
import ctypes as ct
from hashlib import sha256
import json,re,subprocess
import numpy as np
from scipy.stats import qmc
from v5ad_limits import functions
from v5ad4 import fc,ROOT
WORK=ROOT/'build/v7rv'

def kernel():
    ants=functions('core/ants.f','sant sd30y5map A30y5map sa30y5map')
    ants+=functions('core/kinematics.f','DAK')
    ants+='      function dot('+(ROOT/'src/v6ab.f').read_text().split('      function dot(')[-1]
    blocks=[]
    outer=(ROOT/'src/v6ab5.f').read_text()
    for tag,code in [('A345dsD40','da'),('AN0c','b')]:
        text=functions('Zqq/aversub1ZQ.f',tag)
        fac=re.search(r'^      fac\s*=\s*(\S+)',text,re.M).group(1)
        entries=[re.search(r'^      (?:   )?wtsoft =.*?(?:\n     [.] .*?)*\n(?=         )',line,re.S|re.M)[0]
                 for line in text.split('      call pmap5to4to3(')[1:] if 'wtsoft =' in line]
        # The plot callbacks receive identical negative weight for both permutations.
        weights=re.findall(r'\b'+tag+r'\(\d,\d,\d,\d,\d,([^)]*)\)',outer)
        assert len(weights)==2 and weights[0]==weights[1]
        blocks.append('      fac='+fac)
        for k,wt in enumerate(entries):
            out=1 if code=='da' else 2
            if out==1 and k<4:
                assert '*sd30y5map(w12,w13,w23)' in wt
                blocks.extend(['      x12=r(5)','      x13=r(4)'])
            else:
                assert '*A30y5map(w12,w13,w23)' in wt
                blocks.extend(['      x12=r(4)','      x13=r(5)'])
            blocks.append(wt.rstrip())
            for i in [1,2]:
                blocks.append('      ans(%d)=ans(%d)+(%s)*wtsoft'%(out,out,weights[i-1]))
        assert len(entries)==(6 if code=='da' else 1)
    body="""
      subroutine value(q,r,ans)
      implicit real*8(a-h,j,o-z)
      common/mapmomenta/p5(4,5),p4(4,4),p3(4,3)
      dimension q(4,6),ans(2),r(7)
      p5(:,2)=q(:,1)
      p4(:,1)=q(:,2)
      p4(:,3)=q(:,3)
      p3(:,1)=q(:,4)
      p3(:,2)=q(:,5)
      p3(:,3)=q(:,6)
      ans=0d0
      w12=r(1)
      w13=r(2)
      w23=r(3)
      x12=r(4)
      x13=r(5)
      x23=r(6)
      var=r(7)
"""+'\n'.join(blocks)+'\n      end\n'
    src=ants+body+DRIVER
    WORK.mkdir(parents=True,exist_ok=True)
    stem='rr_'+sha256(src.encode()).hexdigest()[:12]
    (WORK/(stem+'.f')).write_text(src)
    subprocess.run(fc()+['-ffixed-line-length-72','-O2','-fPIC','-freal-8-real-10','-c',stem+'.f'],cwd=WORK,check=True)
    subprocess.run(['gcc','-shared',stem+'.o','-l:libgfortran.so.5','-lm','-o',stem+'.so'],cwd=WORK,check=True)
    lib=ct.CDLL(str(WORK/(stem+'.so')))
    return lib.rr_

DRIVER="""
      subroutine rr(n,x,out)
      implicit real*8(a-h,j,o-z)
      real(8) x(7,n),out(2,n)
      dimension q(4,6),r(7),ans(2),s(4)
      pi=acos(-1d0)
      do i=1,n
        xi=x(1,i)
        t=sin(pi*x(2,i)/2)**2
        phi=pi*x(3,i)
        fk=x(4,i)
        y=sin(pi*x(5,i)/2)**2
        up=x(6,i)**2
        ht=x(7,i)**2
        htot=ht
        si=fk*htot
        sj=y*(1-fk)*htot
        sk=(1-y)*(1-fk)*htot
        r(1)=si
        r(2)=sj
        r(3)=sk
        r(4)=htot
        q=0d0
        q(3,2)=sqrt(si)/2
        q(4,2)=sqrt(si)/2
        q(3,3)=-sqrt(si)/2
        q(4,3)=sqrt(si)/2
        s(1)=sqrt(sj*sk/si)
        s(2)=0d0
        s(3)=(sk-sj)/(2*sqrt(si))
        s(4)=(sk+sj)/(2*sqrt(si))
        call DAK(sj,sk,si,a,b,c)
        q(:,4)=a*q(:,2)+b*s+c*q(:,3)
        q(:,5)=q(:,2)+q(:,3)+s-q(:,4)
        call DAK(xi*t,xi*(1-t),1-xi,a,b,c)
        h=a*t+c*(1-t)
        out(:,i)=0
        do k=1,2
          if(k.eq.2) h=t
          q(4,1)=sqrt(si)*xi/2
          q(3,1)=q(4,1)*(1-2*h)
          q(1,1)=sqrt(si*h*(1-h))*xi*cos(phi)
          q(2,1)=sqrt(si*h*(1-h))*xi*sin(phi)
          do l=1,2
            q(1,1)=-q(1,1)
            xm=dot(q(1,1),q(1,4))
            xn=dot(q(1,1),q(1,5))
            do ip=1,2
              q(:,6)=q(:,ip+3)
              if (ip.eq.1) then
                jac=xm/(xm+xn)
                r(5)=up*jac*(1-htot)
                r(6)=(1-up*jac)*(1-htot)
              else
                jac=xn/(xm+xn)
                r(5)=(1-up*jac)*(1-htot)
                r(6)=up*jac*(1-htot)
              endif
              r(7)=2*r(4)*r(5)*r(6)
     .             /((r(4)+r(5))*(r(4)+r(6))*(r(5)+r(6)))
              call value(q,r,ans)
              if (k.eq.1) out(:,i)=out(:,i)-ans*jac/2
              if (k.eq.2) out(:,i)=out(:,i)+ans*jac/2
            enddo
          enddo
        enddo
        out(:,i)=out(:,i)*si*xi*(1-fk)*htot*(1-htot)
     .   *pi*pi*sqrt(t*(1-t)*y*(1-y))*4*x(6,i)*x(7,i)
      enddo
      end
"""
def run(power=16,count=8):
    rr=kernel()
    allvals=[]
    for seed in range(7375,7375+count):
        gen=qmc.Sobol(7,bits=52,seed=seed)
        total=np.zeros(2)
        maxabs=np.zeros(2)
        for _ in range(2**max(0,power-14)):
            x=gen.random(2**min(power,14)).astype(np.longdouble)
            out=np.zeros((len(x),2),dtype=np.longdouble)
            rr(ct.byref(ct.c_int(len(x))),ct.c_void_p(x.ctypes.data),ct.c_void_p(out.ctypes.data))
            if not np.isfinite(out).all():raise ArithmeticError('RR')
            total+=out.sum(0)/2**power
            maxabs=np.maximum(maxabs,np.max(abs(out),axis=0)/2**power)
        print(seed,total,maxabs,flush=True)
        allvals.append(total)
    V=np.asarray(allvals);M=np.column_stack((V,72*V[:,0]+8*V[:,1]))
    result=dict(power=power,first_seed=7375,rows=M.tolist(),mean=M.mean(0).tolist(),
                se=(M.std(0,ddof=1)/np.sqrt(count)).tolist())
    print(result['mean'],result['se'])
    return result
if __name__=='__main__':
    obj=run(16,12)
    (ROOT/'results/v7rv_rr.json').write_text(json.dumps(obj,indent=1)+'\n')
