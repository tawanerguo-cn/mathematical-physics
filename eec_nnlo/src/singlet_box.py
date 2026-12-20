"""BDK vector-loop gamma* to q qbar g g, hep-ph/9708239.
All outgoing momenta, index order q, qbar, g, g, e+, e-.
The two primitive functions Fvs and Fvf combine with a MINUS sign.
"""
from mpmath import mp
from functools import lru_cache

E34=(1,2,4,3,5,6)
E12=(2,1,3,4,5,6)
E56=(1,2,3,4,6,5)
E16_25=(6,5,3,4,2,1)
FLIP2=(2,1,4,3,6,5)
FLIP3=(5,6,4,3,1,2)

def spinor(p):
    E,x,y,z=map(mp.mpf,p)
    sign=1 if E>0 else -1
    x,y,z,E=sign*x,sign*y,sign*z,sign*E
    if z>=0:
        a=mp.sqrt(E+z)
        b=(x+mp.j*y)/a
    else:
        b=mp.sqrt(E-z)
        a=(x-mp.j*y)/b
    fac=1 if sign==1 else mp.j
    return (fac*a,fac*b),(fac*mp.conj(a),fac*mp.conj(b))

class K:
    def __init__(self,spin):
        def det(x,y):
            return x[0]*y[1]-x[1]*y[0]
        self.spin=spin
        ix=range(1,7)
        self.a={(i,j):det(spin[i-1][0],spin[j-1][0]) for i in ix for j in ix}
        self.b={(i,j):-det(spin[i-1][1],spin[j-1][1]) for i in ix for j in ix}
        self.s={(i,j):mp.re(self.a[i,j]*self.b[j,i]) for i in ix for j in ix}
    def relabel(self,order,flip=False):
        k=object.__new__(K)
        a,b=(self.b,self.a) if flip else (self.a,self.b)
        def permute(T):
            return {(i,j):T[order[i-1],order[j-1]] for i,j in T}
        k.a,k.b,k.s=map(permute,(a,b,self.s))
        return k
    def h(self,i,r,j):
        if isinstance(r,int):r=(r,)
        return sum(self.a[i,m]*self.b[m,j] for m in r)
    def t(self,i,j,k):
        return self.s[i,j]+self.s[j,k]+self.s[i,k]
    def aa(self,i,j,k,l):
        return self.a[i,j]*self.b[j,k]*self.a[k,l]
    def bb(self,i,j,k,l):
        return self.b[i,j]*self.a[j,k]*self.b[k,l]

def kinematics(p,axis=(0,0,1)):
    """Four outgoing momenta with total q=(Q,0,0,0). Axis is unit e+ direction."""
    E=sum(mp.mpf(r[0]) for r in p)/2
    v=[E*mp.mpf(x) for x in axis]
    p5=[-E]+v
    p6=[-E]+[-x for x in v]
    return K([spinor(q) for q in list(p)+[p5,p6]])

def L0(r):
    if r==1:return -mp.one
    return mp.log(r)/(1-r)

def L1(r):
    if r==1:return -mp.one/2
    return (L0(r)+1)/(1-r)

def li(x):
    return mp.polylog(2,x)

def easy(s,t,v,w):
    """BDK (II.5), all Mandelstam variables positive."""
    return (-li(1-v/s)-li(1-v/t)-li(1-w/s)-li(1-w/t)
            +li(1-v*w/(s*t))-mp.log(s/t)**2/2)

def triangle(v,s,w):
    """Pure timelike, w largest. BDK (II.9)-(II.13)."""
    v,s,w=sorted([v,s,w])
    d=mp.sqrt((w-v-s)**2-4*v*s)
    if not d>0:raise ValueError('Degenerate triangle')
    a=2*v/(w-v-s+d)
    b=2*s/(w-v-s+d)
    return -(2*(li(-a)+li(-b))+mp.log(a)*mp.log(b)+mp.log(b/a)*mp.log((1+b)/(1+a))+mp.pi**2/3)/d

def hard(s,t,v,w,I):
    """BDK (II.3), includes the triangle."""
    return (-li(1-v/t)-li(1-w/t)-mp.log(s/t)**2/2+mp.log(s/v)*mp.log(s/w)/2+
            ((s-v-w)/2+v*w/t)*I)

def pp_sub(k):
    a,h=k.a,k.h
    t,v=k.t(1,2,3),k.s[1,2]
    return (a[1,2]*h(5,3,1)**2*L1(t/v)/v**2+
            a[5,2]*h(5,3,1)*L0(t/v)/v)/(a[5,6]*a[3,4]**2)

def pp_s(k,box):
    a,b=k.a,k.b
    t,u=k.t(1,2,3),k.t(1,2,4)
    v,w=k.s[1,2],k.s[5,6]
    d=a[1,2]*a[5,6]
    r=a[3,4]
    return (-a[2,3]*a[2,4]*a[3,5]*a[4,5]*box/(d*r**4)
          -(a[2,4]*a[3,5]+a[2,3]*a[4,5])/(d*r**3)*
          (k.aa(5,3,1,2)*L0(t/v)/v+k.aa(5,6,4,2)*L0(t/w)/w+a[5,2]*mp.log(t/u)/2)
          -pp_sub(k)-pp_sub(k.relabel(E16_25))
          +(a[2,5]**2/d-b[1,6]**2/(b[1,2]*b[5,6]))/(2*r**2))

def pp(k):
    """Fvs and Fvf of (11.1) and (11.2), 1+ 2- 3+ 4+ 5- 6+."""
    B=easy(k.t(1,2,3),k.t(1,2,4),k.s[1,2],k.s[5,6])
    a=k.a
    return pp_s(k,B)+pp_s(k.relabel(E34),B),-a[2,5]**2*B/(a[1,2]*a[5,6]*a[3,4]**2)

def pm_inner(k,I):
    """Terms inside the curly bracket of (11.6) and inner bracket of (11.7)."""
    a,b,h=k.a,k.b,k.h
    t,u=k.t(1,2,3),k.t(1,2,4)
    v,s,w=k.s[1,2],k.s[3,4],k.s[5,6]
    d12,d56=v-s-w,w-v-s
    D=d56*d56-4*v*s
    H=h(3,(1,2),4)
    R=h(4,(1,2),3)
    U=a[2,5]*t+k.aa(2,1,6,5)
    A=2*b[1,2]*h(2,3,6)/(b[5,6]*H**2)*(
          h(3,(1,2),6)*h(2,(1,3),4)/H*L0(t/v)/v
          -h(2,3,6)*(L0(t/v)-L1(t/v)/2)/v)
    B=(3*d56*h(2,(3,4),1)*h(5,(3,4),6)*R/(H*D**2)
          +2*h(3,2,1)*b[4,6]*(t-u)*U/(H**3*D)
          -(2*h(2,3,6)*(t-u)+d12*U/a[5,6])*h(5,2,1)/(H**2*D)
          +(a[1,2]*b[1,6]**2/b[5,6]+b[1,2]*a[2,5]**2/a[5,6]-2*a[2,5]*b[1,6])*R/(2*H*D))
    return A-B*mp.log(v/s),-b[1,3]*a[4,5]*h(2,(1,3),6)*I/(2*t*H)

def pm_half(k,I):
    a,b,h=k.a,k.b,k.h
    t,u=k.t(1,2,3),k.t(1,2,4)
    v,s,w=k.s[1,2],k.s[3,4],k.s[5,6]
    d34=s-v-w
    D=d34*d34-4*v*w
    H=h(3,(1,2),4)
    R=h(4,(1,2),3)
    X=a[2,3]*b[4,6]
    Y=a[1,2]*b[5,6]
    U=h(2,(1,4),6)
    B=hard(s,t,v,w,I)
    A=-2*X*h(3,(1,2),6)*h(2,(5,6),4)*t*B/(Y*H**4)
    C=(2*X*(b[1,2]*a[5,6]*X-h(5,(2,4),1)*H)*R*(t-u)/(H**3*D)
       -3*(s*d34*h(2,(3,4),1)*h(5,(3,4),6)/D-h(2,3,1)*h(5,4,6)
                     -h(2,4,1)*h(5,3,6))*R/(H*D)
       -b[1,4]*a[3,5]*X*R**2/(H**2*D)-b[1,3]*a[4,5]*a[2,4]*b[3,6]/D)*I
    E=(2*X*t*U/(Y*H**3)-(U**2+2*h(2,3,6)*h(2,4,6))/(Y*H**2))*mp.log(t/s)
    G=(b[1,6]*R*(b[1,6]*d34-2*k.bb(1,2,5,6))/(b[1,2]*b[5,6]*H*D)
       +(U**2+h(2,1,6)*h(2,5,6))/(Y*H**2))
    S1,F1=pm_inner(k,I)
    S2,F2=pm_inner(k.relabel(FLIP3,True),I)
    return A+C+E+G+S1+S2,-h(2,(1,3),6)**2*B/(Y*H**2)+F1+F2

def pm(k):
    """Fvs and Fvf of (11.6) and (11.7), 1+ 2- 3+ 4- 5- 6+."""
    I=triangle(k.s[1,2],k.s[3,4],k.s[5,6])
    x,y=pm_half(k,I)
    a,b=pm_half(k.relabel(FLIP2,True),I)
    return x+a,y+b

def F(k,helicities='++'):
    """A^v_{6;4} = i c_Gamma F, for 1+ 2- and 5- 6+."""
    if helicities=='++':return -sum(pp(k))
    if helicities=='+-':return -sum(pm(k))
    if helicities=='-+':return -sum(pm(k.relabel(E34)))
    if helicities=='--':return -sum(pp(k.relabel((2,1,3,4,6,5),True)))
    raise ValueError('helicities must be ++,+-,-+,--')

def ordered(k,hel,alternate=False):
    """Tree/i in q,g,g,qbar order of BDK section 8, not the order of F()."""
    a,b,h=k.a,k.b,k.h
    s,w=k.s[2,3],k.s[5,6]
    t,u=k.t(1,2,3),k.t(2,3,4)
    if hel=='++':
        return -a[4,5]**2/(a[1,2]*a[2,3]*a[3,4]*a[5,6])
    if hel=='+-':
        L=h(5,(3,4),2)
        R=h(3,(1,2),6)
        if alternate:
            return (a[5,4]*b[4,2]*b[1,2]*L/(b[2,3]*b[3,4]*a[5,6])
                   +a[3,1]*b[1,6]*a[3,4]*R/(a[1,2]*a[2,3]*b[5,6])
                   -R*L/(a[1,2]*b[3,4]))/(t*u)
        return (a[3,1]*b[1,2]*a[4,5]*R/(a[1,2]*t)
               -a[3,4]*b[4,2]*b[1,6]*L/(b[3,4]*u)
               -L*R/(a[1,2]*b[3,4]))/(s*w)
    if hel=='-+':
        L=h(5,(2,4),3)
        R=h(2,(1,3),6)
        if alternate:
            return (b[1,3]**2*a[4,5]*L/(b[1,2]*b[2,3]*a[5,6])
                   -a[2,4]**2*b[1,6]*R/(a[2,3]*a[3,4]*b[5,6])
                   +b[1,3]*a[2,4]*b[1,6]*a[4,5]/(b[1,2]*a[3,4]))/(t*u)
        return (-b[1,3]**2*a[4,5]*R/(b[1,2]*t)
               +a[2,4]**2*b[1,6]*L/(a[3,4]*u)
               +b[1,3]*a[2,4]*b[1,6]*a[4,5]/(b[1,2]*a[3,4]))/(s*w)
    raise ValueError('use the parity transform for --')

def tree(k,hel='++',alternate=False):
    """Symmetric color projection T=(tree(34)+tree(43))/i. Order q,qbar,g,g."""
    if hel=='--':
        return tree(k.relabel((2,1,3,4,6,5),True),'++')
    return (ordered(k.relabel((1,3,4,2,5,6)),hel,alternate)
           +ordered(k.relabel((1,4,3,2,5,6)),hel[::-1],alternate))

def kernel(p,axes=((1,0,0),(0,1,0),(0,0,1))):
    """Coefficient stripped of kappa, including identical gluon 1/2!, before W.
    Measure (16 pi^2)^2 dPhi4/dPhi2. p in q rest frame. axes orthonormal.
    """
    val=mp.zero
    for n in axes:
        k=kinematics(p,n)
        for l in [k,k.relabel(E56)]:
            for hel in ('++','+-','-+','--'):
                val+=mp.re(mp.conj(tree(l,hel))*F(l,hel))
    return val/16

def weighted(p,weight):
    """W is a smooth test function on z. Diagonal terms are not included."""
    Q=sum(mp.mpf(r[0]) for r in p)
    k=kinematics(p)
    W=mp.zero
    for i in range(4):
        for j in range(i):
            h=4*mp.mpf(p[i][0])*mp.mpf(p[j][0])
            W+=h/(2*Q*Q)*weight(k.s[i+1,j+1]/h)
    return W*kernel(p)

# Optional source-level comparison. The driver reads angular spinor products
# and invariants, and delegates all scalar functions and amplitudes to MCFM.
_DRIVER="""
program box_test
implicit none
include 'types.f'
include 'mxpart.f'
include 'zprods_decl.f'
include 'sprods_com.f'
include 'heldefs.f'
integer i,j,st
real(dp) r1,r2,r3,r4
complex(dp) Fvs,Fvf,a6treeg
do
  read(*,*,end=99) st
  do i=1,6
    do j=1,6
      read(*,*) r1,r2,r3,r4,s(i,j)
      za(i,j)=cmplx(r1,r2,dp)
      zb(i,j)=cmplx(r3,r4,dp)
    end do
  end do
  write(*,'(10es27.17)') Fvs(st,1,2,3,4,5,6,za,zb),Fvf(st,1,2,3,4,5,6,za,zb),&
    a6treeg(hqpgpgpqbm,1,3,4,2,5,6,za,zb),a6treeg(hqpgpgmqbm,1,3,4,2,5,6,za,zb),&
    a6treeg(hqpgmgpqbm,1,3,4,2,5,6,za,zb)
end do
99 continue
end program
"""

def mcfm_compare(ks,archive):
    """Compile only the routines in use, in a temporary directory."""
    from pathlib import Path
    import hashlib,shutil,subprocess,tempfile,tarfile,shlex,os
    archive=Path(archive)
    if hashlib.sha256(archive.read_bytes()).hexdigest()!='db52a8d824309b3573eca3bcfc46016a076092bca31068ceabd63f026b4913fd':
        raise ValueError('Requires the pinned MCFM-10.3.1 archive')
    routines=['src/BDK/fvs.f','src/W2jet/fvf.f','src/W2jet/a6treeg.f','src/Wbb/t.f',
              'src/Wbb/i3m.f','src/Wbb/lfunctions.f','src/Need/lnrat.f',
              'lib/SpecialFunctions/ddilog.f','lib/SpecialFunctions/dclaus.f']
    root=Path(__file__).resolve().parents[1]
    fc=shlex.split(os.getenv('FC','gfortran'))
    if not shutil.which(fc[0]):
        fc=[str(root/'refs/reference/local/usr/bin/x86_64-linux-gnu-gfortran-14'),
            '-B/usr/lib/gcc/x86_64-linux-gnu/14/','-B/usr/libexec/gcc/x86_64-linux-gnu/14/']
    with tempfile.TemporaryDirectory() as work:
        path=Path(work)
        with tarfile.open(archive,'r:gz') as tf:
            for f in tf:
                name=f.name.split('/',1)[-1]
                if f.isfile() and (name in routines or name.startswith('src/Inc/')):
                    (path/Path(name).name).write_bytes(tf.extractfile(f).read())
        (path/'driver.f90').write_text(_DRIVER)
        subprocess.run(fc+['-O2','-ffixed-line-length-none','-o','check','driver.f90']+
                       [Path(r).name for r in routines],check=True,cwd=work)
        cases=[]
        lines=[]
        for i,k in enumerate(ks):
            for st,func in [(5,pp),(6,pm)]:
                lines.append(str(st))
                for ij in sorted(k.a):
                    x,y=k.a[ij],k.b[ij]
                    lines.append(' '.join(map(str,[x.real,x.imag,y.real,y.imag,k.s[ij]])))
                v=k.relabel((1,3,4,2,5,6))
                cases.append((i,st,(*func(k),*[ordered(v,h) for h in ['++','+-','-+']])))
        proc=subprocess.run([str(path/'check')],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
        rows=proc.stdout.splitlines()
        assert len(rows)==len(cases)
        result=[]
        for (i,st,expected),row in zip(cases,rows):
            data=list(map(mp.mpf,row.split()))
            assert len(data)==10
            values=[mp.mpc(a,b) for a,b in zip(data[::2],data[1::2])]
            errors=[abs(a-b)/abs(a) for a,b in zip(expected,values)]
            result.append(dict(point=i,st=st,mcfm=[mp.nstr(x,18) for x in values],
                           relative=[float(x) for x in errors]))
        return result

def event(v):
    """Three exact spatial vectors specify a massless four-body point at Q=1."""
    p=[list(map(mp.mpf,x)) for x in v]
    p.append([-sum(y) for y in zip(*p)])
    e=[mp.sqrt(sum(i*i for i in x)) for x in p]
    E=sum(e)
    return [[a/E]+[b/E for b in x] for a,x in zip(e,p)]

def example(i=0):
    return event([[(2,1,1),(-1,-3,1),(1,-1,-3)],
                  [(-2,1,4),(3,-3,2),(-1,-1,-3)],
                  [(6,1,2),(-1,-2,1),(-2,3,-1)]][i])

def check_rotation(k,hel):
    """Linearity of the loop in the splitting current at fixed k1+k2."""
    def value(c,s):
        first,second=k.spin[:2]
        rotate=lambda u,v:tuple(tuple(u*x+v*y for x,y in zip(r,t)) for r,t in zip(first,second))
        return F(K([rotate(c,s),rotate(-s,c)]+k.spin[2:]),hel)
    a,b=value(1,0),value(0,1)
    c=s=mp.sqrt(mp.mpf('.5'))
    d=2*value(c,s)-a-b
    c,s=mp.mpf(5)/13,mp.mpf(12)/13
    return abs(value(c,s)-(a*c*c+b*s*s+d*c*s))

def checks(archive=None):
    def fmt(x):return mp.nstr(x,30)
    report={'order':'q,qbar,g,g, Q=1, dPi4 before measurement, kappa stripped','points':[]}
    with mp.workdps(48):
        ks=[]
        for i in range(3):
            p=example(i)
            k=kinematics(p)
            ks.append(k)
            row=dict(point=i)
            errs={}
            errors=lambda a,b:abs(a-b)/(1+abs(a))
            errs['tree']=max(errors(tree(k,h),tree(k,h,True)) for h in ['+-','-+'])
            errs['exchange']=max(errors(F(k,h),F(k.relabel(E16_25),h)) for h in ['++','+-'])
            errs['current_linear']=max(check_rotation(k,h) for h in ['++','+-'])
            val=kernel(p)
            axes=((1,0,0),(0,mp.mpf(3)/5,mp.mpf(4)/5),(0,-mp.mpf(4)/5,mp.mpf(3)/5))
            errs['rotate_axes']=errors(val,kernel(p,axes))
            errs['quark_exchange']=errors(val,kernel([p[1],p[0],p[2],p[3]]))
            errs['gluon_exchange']=errors(val,kernel([p[0],p[1],p[3],p[2]]))
            row.update(F={h:fmt(F(k,h)) for h in ['++','+-','-+','--']},
                       kernel=fmt(val),errors={k:fmt(x) for k,x in errs.items()})
            assert max(errs.values())<mp.mpf('1.e-39'),errs
            report['points'].append(row)
        if archive:
            report['external']=mcfm_compare(ks,archive)
            assert max(x for row in report['external'] for x in row['relative'])<1e-9
    with mp.workdps(100):
        report['limits']=[]
        for j in [2,4,6,8]:
            d=mp.mpf(10)**(-j)
            for kind,v in [('gram',[(1,0,0),(-1,0,d),(0,2,0)]),
                           ('gg', [(-2,-d,-1),(-1,0,1),(1,0,0)])]:
                p=event(v)
                k=kinematics(p)
                s=k.s
                D=(1-s[1,2]-s[3,4])**2-4*s[1,2]*s[3,4]
                h=kernel(p)
                with mp.workdps(70):
                    low=kernel(event(v))
                err=abs(h-low)/(1+abs(h))
                assert err<mp.mpf('1.e-26')
                report['limits'].append(dict(kind=kind,d=fmt(d),s34=fmt(s[3,4]),gram=fmt(D),
                         kernel=fmt(h),precision_shift=fmt(err)))
    return report

if __name__=='__main__':
    import argparse,json
    from pathlib import Path
    parser=argparse.ArgumentParser()
    parser.add_argument('--mcfm',type=Path)
    args=parser.parse_args()
    data=checks(args.mcfm)
    output=Path(__file__).resolve().parents[1]/'results'
    output=output/('singlet_box_mcfm.json' if args.mcfm else 'singlet_box.json')
    output.write_text(json.dumps(data,indent=2)+'\n')
    print('Passed checks:',output.name)
