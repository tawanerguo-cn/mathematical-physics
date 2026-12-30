"""D hard real and counterevent comparisons on massless unresolved rays."""
import re,hashlib,json,subprocess
from mpmath import mp
from amplitude_antenna import read_member
from v5ad import TREE_HASH, ROOT, ORDERS
from v5ad4 import VIRT_HASH,loop_source,compile_code
HASHES={
 'core/ants.f':'fbfc353ece02bda146c3a84823b645d66170955000c093da0d3790ef282ad5bc',
 'core/kinematics.f':'a3e9508e1247ebaa049709660d7af29fd2ec2f4f443e58a75f30df6f093ed5a9',
 'Zqq/treeZQ.f':TREE_HASH,
 'Zqq/virtZQ.f':VIRT_HASH,
 'Zqq/aversub0ZQ.f':'b987815ed2c11302228373a6cbc07163dcdc963c2330d37201d5758a6b9a9a1c',
 'Zqq/aversub1ZQ.f':'ceecb62c1dff92d7677584bc2ab6bf24394c6d644678305b886b14d6d7a99e43',
 'Zqq/aversub2ZQ.f':'919b676672a9fa5e3358aa67325e8647a3580f3050b328016daab398e91a7205',
}

def functions(file,names):
    raw=read_member('src/'+file)
    assert hashlib.sha256(raw).hexdigest()==HASHES[file]
    code=raw.decode()
    return ''.join(re.search(r'^      (?:real\(8\) )?(?:subroutine|function) '+name+r'\(.*?^      end\s*$',code,re.S|re.M|re.I)[0]+'\n'
                   for name in names.split())

def build(repair):
    src=functions('Zqq/treeZQ.f','A14352 A15432 T')
    src+=functions('core/ants.f','A30y5map sa30y5map sd30y5map E30y5map Q30y5map A30y5 G30y5 A40 B40 B40i E40G E40i E30 E31 sd30 A31 FCF FCA Rli')
    src+=functions('core/kinematics.f','DAK DAK2 pmap5to4 pmap5to3 pmap5to4to3C pmap5to4to3D pmap4to3old')
    for name,legs in [('A14352s','i2,i5,i3,i4'),('A15432s','i1,i5,i4,i3')]:
        term=functions('Zqq/aversub0ZQ.f',name)
        old='B40(s12,s13,s14,s23,s24,s34)*var'
        assert term.count(old)==1
        src+=term.replace(old,'spinB('+legs+')')
    src+=functions('Zqq/aversub1ZQ.f','B50ads')
    src+=functions('Zqq/aversub2ZQ.f','VS1bcNFN')
    src+=functions('Zqq/virtZQ.f','LNF').replace('7**s12','7*s12')
    src+=loop_source().replace('rescthr=1d-6','rescthr=1d-40')
    src=src.replace('3.141592653589793238d0','acos(-1d0)')
    src+=r'''
      program probe
      implicit real*8(a-h,l,m,o-z)
      integer mode
      common/yij5/y(5,5)
      common/spinblock/mode
      common/yij4/v(4,4)
      common/pmom/p(4,5)
      common/plots/plot
      logical plot
      plot=.false.
      do
        read(*,*,end=100)n,mode,p
        do i=1,n
          do j=1,n
            y(i,j)=p(4,i)*p(4,j)*sum((p(1:3,i)/p(4,i)
     .                  -p(1:3,j)/p(4,j))**2)
          enddo
        enddo
        a=y(1,2)
        b=y(1,3)
        c=y(1,4)
        d=y(2,3)
        e=y(2,4)
        f=y(3,4)
        obs=moment(n,p)
        if(n.eq.5)then
          g=y(1,5)
          h=y(2,5)
          u=y(3,5)
          w=y(4,5)
          r=obs*(A14352(a,b,c,g,d,e,h,f,u,w)
     .          +A15432(a,b,c,g,d,e,h,f,u,w))/32d0
          s=(A14352s(1,2,3,4,5,0d0)+A15432s(1,2,3,4,5,0d0))/32d0
          t1=B50ads(1,2,3,4,5,0d0)/16d0
        else
          v=y(1:4,1:4)
          call setup(a,b,c,d,e,f)
          amp1=LNF(1,2,4,8)/64d0
     .        +(log(f)/6d0-7d0/12d0)*A40(a,b,c,d,e,f)
          amp2=uc12(1,2,4,8)/64d0
     .        +(19d0/8d0+31d0/36d0-log(f)/6d0
     .        -3d0*log(b*c*d*e)/16d0)*B40(a,b,c,d,e,f)
          r=(amp1+amp2)*obs
          s=VS1bcNFN(1,2,3,4,0d0)/4d0
          t1=0d0
        endif
        write(*,'(3(es46.36e3,1x))')r,s,t1
      enddo
 100  end

      function spinB(ia,iu,ib,ic)
      implicit real*8(a-h,m,o-z)
      integer mode
      common/yij5/y(5,5)
      common/pcut/p(4,5)
      common/spinblock/mode
      common/s4/a,b,c,d,e,f
      dimension q(4,5),ax(3),v(3),s(4,4)
      spinB=B40(a,b,c,d,e,f)*moment(4,p)
      if(mode.eq.0)return
      u=y(ia,iu)+y(ib,iu)+y(ia,ib)
      t=y(ia,iu)*y(ib,iu)/u**2
      if(mode.eq.2)t=sqrt(t)
      t=t*(u+y(ia,ic)+y(ib,ic)+y(iu,ic))
      if(f.ge.t)return
      q=p
      ax=p(1:3,3)+p(1:3,4)
      ax=ax/sqrt(sum(ax**2))
      v=p(1:3,3)
      q(1:3,3)=ax*sum(ax*v)
     .      +cshift(ax,1)*cshift(v,2)-cshift(v,1)*cshift(ax,2)
      q(1:3,4)=p(1:3,4)+v-q(1:3,3)
      do i=1,4
        do j=i+1,4
          s(i,j)=q(4,i)*q(4,j)*sum((q(1:3,i)/q(4,i)
     .              -q(1:3,j)/q(4,j))**2)
        enddo
      enddo
      spinB=(spinB+B40(a,s(1,3),s(1,4),s(2,3),s(2,4),f)
     .      *moment(4,q))/2d0
      end

      function moment(n,p)
      implicit real*8(a-h,m,o-z)
      real*8 p(4,5)
      moment=0d0
      do i=1,n
        do j=1,i-1
          z=sum((p(1:3,i)/p(4,i)-p(1:3,j)/p(4,j))**2)/4d0
          moment=moment+4d0*p(4,i)*p(4,j)*z*(1d0-z)
        enddo
      enddo
      end

      subroutine ecuts(n,x,i)
      implicit real*8(a-h,m,o-z)
      common/pcut/ppar(4,5)
      x=moment(n,ppar)
      i=1
      end

      subroutine distrib(x)
      implicit real*8(a-h,o-z)
      x=1d0
      end

      subroutine bino(i,x,j)
      implicit real*8(a-h,o-z)
      stop 'unexpected plot'
      end

      function rli2(x)
      implicit real*8(a-z)
      rli2=li2(x)
      end
'''
    old="call pmap5to3(i5,i3,i4,i1,i2,1,3,2)"
    assert src.count(old)==1
    if repair:
        src=src.replace(old,"call pmap5to3(i5,i3,i4,i1,i2,3,1,2)")
    return compile_code(src,'probe2' if repair else 'probe')

def cross(u,v):
    return mp.matrix([u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in range(3)])

def normalize(x):
    return x/mp.norm(x)

def make(n,col,soft,e):
    # Stereographic coordinates, prior to CM boost.
    base=((-5,2),(1,-4),(7,3),(-3,-5),(2,4))
    E=(6,4,5,7,3)
    p=[]
    for i in range(1,n+1):
        a,b=mp.matrix(base[i-1])/5
        for group in col:
            if i in group:
                a0,b0=mp.matrix(base[group[0]-1])/5
                a,b=a0+e*(a-a0),b0+e*(b-b0)
        k=mp.matrix([2*a,2*b,1-a*a-b*b])
        h=E[i-1]*(e if i in soft else 1)
        p.append((normalize(k)*h,h))
    Q=sum(k for k,h in p)
    T=sum(h for k,h in p)
    m=mp.sqrt(T*T-mp.fdot(Q,Q))
    return [((k+Q*((mp.fdot(k,Q)/(m+T)-h)/m))/m,(h*T-mp.fdot(k,Q))/m**2) for k,h in p]

def rotate(p,legs):
    n=normalize(sum(p[i-1][0] for i in legs))
    return [(n*mp.fdot(k,n)+cross(n,k),e) if i+1 in legs else (k,e) for i,(k,e) in enumerate(p)]

def evaluate(program,points,mode=0):
    data=[]
    for p in points:
        n=len(p)
        assert abs(sum(h for k,h in p)-1)<mp.mpf('1e-50')
        assert mp.norm(sum(k for k,h in p))<mp.mpf('1e-50')
        assert max(abs(mp.norm(k)-h) for k,h in p)<mp.mpf('1e-50')
        for order in ORDERS:
            items=[str(n),str(mode)]
            for i in order:
                if int(i)>n:items+=['0']*4
                else:
                    k,h=p[int(i)-1]
                    items.extend(mp.nstr(x,40) for x in [*k,h])
            data.append(' '.join(items))
    s=subprocess.check_output([program],input='\n'.join(data)+'\n',text=True)
    out=[mp.matrix([mp.mpf(t) for t in row.split()]) for row in s.splitlines()]
    assert len(out)==len(data)
    return [sum(out[i:i+4])/4 for i in range(0,len(out),4)]
def ratio(y):
    a,b,c=y
    return float((a-b-c)/a)
def symmetric(e):
    k=[[mp.sqrt(8),0,-1,3],[-mp.sqrt(8),0,-1,3],[0,8*e,0,8*e],
       [0,-8*e,0,8*e],[0,0,2,2]]
    return [(mp.matrix(t[:3])/(8+16*e),t[3]/(8+16*e)) for t in k]

def test(program,n,spec,mode=0):
    col=[]
    soft=[]
    rotations=[]
    if spec!='symmetric':
        for token in spec.split('+'):
            legs=list(map(int,token[1:]))
            if token[0]=='C': col.append(legs)
            else: soft=legs
        if 'C34' in spec.split('+'):rotations.append([3,4])
        if 'C345' in spec.split('+') or spec=='S5+C34':rotations.append([3,4,5])
    scales=[mp.mpf(10)**(-r) for r in range(1,7)]
    points=[symmetric(e) if spec=='symmetric' else make(n,col,soft,e) for e in scales]
    for group in rotations:points.extend([rotate(p,group) for p in points])
    ys=evaluate(program,points,mode)
    nr=len(scales)
    row=dict(raw=[ratio(y) for y in ys[:nr]])
    if spec=='symmetric':
        row['scaled_real']=[float(y[0]*e**4) for y,e in zip(ys,scales)]
    for r,group in enumerate(rotations,1):
        label='paired'+''.join(map(str,group))
        row[label]=[ratio(sum(ys[i:nr*2**r:nr])) for i in range(nr)]
    return row

def run():
    mp.dps=66
    result={'lambda':[10.**(-r) for r in range(1,7)]}
    for repair in (False,True):
        program=build(repair)
        layer='corrected' if repair else 'original_EG'
        summary={}
        rays=[(5,x) for x in ('C34','S34','C134','C345','symmetric')]
        if repair:
            rays.extend((5,x) for x in ('C15','C35','S5','C15+C34','C34+C345','C15+S5','S5+C34'))
            rays.extend((4,x) for x in ('C13','C34','S3'))
        for n,spec in rays:
            row=test(program,n,spec)
            summary[str(n)+spec]=row
            final=[v[-1] for k,v in row.items() if k!='scaled_real'][-1]
            print(layer,n,spec,'%.5g'%final)
            if repair and spec!='S5+C34':assert abs(final)<4.e-6
            if spec=='symmetric':
                assert abs(row['scaled_real'][-1]-1/12)<1.e-6
                if not repair:assert abs(final-23/36)<5.e-6
        result[layer]=summary
        if repair:
            for mode in (1,2):
                spin={}
                for n,spec in rays:
                    if n!=5: continue
                    if spec not in ('S5+C34','C345','C15+C34','C34+C345','C34','S5','S34','C134'):continue
                    row=test(program,5,spec,mode)
                    spin[spec]=row
                    print('mapped spin',mode,spec,'%.5g'%list(row.values())[-1][-1])
                result['mapped_spin_alpha_'+('1' if mode==1 else 'half')]=spin
    return result

if __name__=='__main__':
    result=run()
    (ROOT/'results/v5ad_limits.json').write_text(json.dumps(result,indent=2)+'\n')
