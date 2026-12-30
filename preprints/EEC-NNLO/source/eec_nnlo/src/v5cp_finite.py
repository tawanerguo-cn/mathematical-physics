"""Independent CDR vs EERAD3 finite four-leg coefficients, pure colour layers."""
from math import prod
from itertools import product
from functools import lru_cache
import json,subprocess
from v5dp_exchange import fortran,ANTS,SIG,VIRT_HASH,fc,ROOT
from v5ad4 import numerical
from v4q_ibp import D,Q,F,POINTS,point,Reduction,load
from v4q_finite import saved,decode,mp,rat,Evaluation
from v4q_poles import bg,bq,born,spin,traces
from v4b_tree import relabel,at
WORK=ROOT/'build/v5cp'

def compile_source():
    text=fortran('src/Zqq/virtZQ.f',VIRT_HASH)
    code=text[text.index('      subroutine setup('):text.index('      function li2(')]
    code=code.replace('1.644934066848226d0','acos(-1d0)**2/6d0')
    code+=r"""
      function li2(x)
      implicit real*8(a-z)
      integer i
      y=min(x,1d0-x)
      v=0d0
      do i=140,1,-1
         v=y*(v+1d0/i**2)
      enddo
      if(x.gt.0.5d0)then
         v=acos(-1d0)**2/6d0-v
         if(x.lt.1d0)v=v-log(x)*log(1d0-x)
      endif
      li2=v
      end
      program checkabc
      implicit real*8(a-h,o-z)
      do
        read(*,*,end=100)a,b,c,d,e,f
        call setup(a,b,c,d,e,f)
        write(*,'(10(es46.36e3,1x))')
     .    fLA34(1,2,4,8),fLA34(1,2,8,4),
     .    fLA(1,2,4,8),fLB34(1,2,4,8),fLB34(1,2,8,4),
     .    fLC(1,2,4,8),fLB(1,2,4,8),
     .    fua14(1,2,4,8), fub14(1,2,4,8),fuc14(1,2,4,8)
      enddo
 100  end
"""
    code+=text[text.index('      function fLA34('):]
    WORK.mkdir(exist_ok=True,parents=True)
    (WORK/'checkabc.f').write_text(code)
    subprocess.run(fc()+['-ffixed-line-length-72','-O0','-freal-4-real-16','-freal-8-real-16','-c','checkabc.f'],cwd=WORK,check=True)
    subprocess.run(['gcc','checkabc.o','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o','checkabc'],cwd=WORK,check=True)
    return WORK/'checkabc'

def cdr(S,ch,tab,part=None):
    r=Reduction(S)
    ev=Evaluation(r)
    FFF,FFA,FAA=(ev.finite(tab[c]) for c in ('FFF','FFA','FAA'))
    a,b,c,d,e,f=[mp.log(rat(v)) for v in S]
    def ant(P,L,k,K):
        # integral of the tree antenna against the D-dimensional Born
        return rat(P[2])+rat(P[1])*(k/2-L)+rat(P[0])*(K-7*mp.pi**2/12-k*L/2+L**2/2)
    def aq(P,L):return ant(P,L,mp.mpf(3),mp.mpf(19)/4)
    def qg(P,L):return ant(P,L,mp.mpf(10)/3,mp.mpf(17)/3)
    def gg(P,L):return ant(P,L,mp.mpf(11)/3,mp.mpf(73)/12)
    if ch=='q':
        x=bq(r)[1] if part is None else exchange(r,part)
        u,v=x,-x/2
        ctr=(0,-(aq(x,b)+aq(x,e))/2,(sum(aq(x,L) for L in (a,c,d,f))-aq(x,b)-aq(x,e))/2)
    else:
        h,t,k=bg(r)
        u,v=h+2*t+k,-t
        ctr=((qg(h,b)+qg(h,e)+gg(h,f)+qg(k,c)+qg(k,d)+gg(k,f))/2,
             -sum(qg(u,L) for L in (b,c,d,e))/2-aq(v,a),
             aq(u,a)/2)
    FFA-=11*rat(u[1])/3
    FAA-=11*rat(v[1])/3
    ren=(FFF/4+FFA/2+FAA,-(FFF+FFA)/2,FFF/4)
    return [(b+i)/2 for b,i in zip(ren,ctr)]

def reference(S,source,swap='raw'):
    a,b,c,d,e,f=[mp.log(rat(v)) for v in S]
    h,t,k=bg(Reduction(S))
    A,B,U=[2*rat(v[0]) for v in (h,k,h+2*t+k)]
    X=rat(at(S)[-1])/2
    if swap=='raw':X=(X+rat(at(S[::-1])[-1])/2)/2
    else:assert swap=='corrected'
    la1,la2,la,lb1,lb2,lc,lb,ua,ub,uc=source
    ff0=(la1+la2)/2-(5*(b+e)/3+11*f/6)*A-(5*(c+d)/3+11*f/6)*B
    ff2=la+lb1+lb2-lc-3*a*(A+B)-10*(b+c+d+e)*U/3+3*a*U
    ff4=lb-3*a*U
    Aq=mp.mpf(19)/4
    Dq=mp.mpf(34)/3
    Fg=mp.mpf(73)/4
    gg=[((A+B)*(Dq+Fg/3)+ff0)/8,
        (-(A+B)*Aq-U*(2*Dq-Aq)-ff2/2)/8,
        (U*Aq+ff4/2)/8]
    ratio=1 if swap=='raw' else mp.mpf('0.5')
    ff2x=ratio*(uc-ua)+(3*(b+e)+4*f/3-mp.mpf(62)/9)*X
    ff4x=ratio*(ua+ub)+3*(a+c+d-f-b-e)*X
    qq=[0,-Aq*X+ff2x/4,Aq*X-ff4x/4]
    return qq,gg

def exchange(r,k):
    x=Q()
    for i,j in product((1,-1),repeat=2):
        words,ds=traces(born(i),k,j)
        g=sum(c*D**int(eq[0])*prod(v**int(l) for v,l in zip(r.S,eq[1:7]))
              for eq,c in spin(words).terms())
        x-=g/(16*prod(r.mass[h] for h in ds))
    assert 2*x[0]==at(r.S if k=='X' else relabel(r.S,(1,0,3,2)))[-1]
    return x

@lru_cache(None)
def rows(k):
    o=load('q_kernel')
    a=[r for r,L in zip(o['rows'],o['labels'])
       if r[0] in ('FFF','FFA','FAA') and all(t[1]==k for t in L)]
    assert len(a)==116
    return dict(rows=a)

def compare(val,ref):
    err=max(abs(a-b)/(1+abs(a)) for a,b in zip(val,ref))
    assert err<mp.mpf('1e-26'),(val,ref,err)
    return dict(cdr=[mp.nstr(x,36) for x in val],reference=[mp.nstr(x,36) for x in ref],
                max_scaled_error=float(err))

def run(program=None):
    mp.dps=55
    fortran('src/Zqq/sigZQ.f',SIG)
    fortran('src/core/ants.f',ANTS)
    program=program or compile_source()
    points=list(map(point,POINTS))
    ordered=[P for S in points for P in (S,relabel(S,(1,0,3,2)))]
    values=numerical(program,ordered)
    result=dict(virt=VIRT_HASH,ants=ANTS,sig=SIG,ordering=['A/2','B/2','C/2'],points=[])
    for j,(S,orig,flip,q,g) in enumerate(zip(points,values[::2],values[1::2],saved('q'),saved('g'))):
        assert S==tuple(map(F,q['S']))==tuple(map(F,g['S']))
        rec=dict(S=q['S'])
        r=Reduction(S)
        direct=bq(r)[0]
        fval=Evaluation(r).finite(decode(q['basis']['Fff']))/8+rat(direct[1])/6
        fref=rat(direct[0])/4*(-mp.mpf(10)/9+2*mp.log(rat(S[5]))/3)
        rec['F_over_2']=compare([fval],[fref])
        gref=reference(S,orig)[1]
        rec['gg']=compare(cdr(S,'g',{k:decode(t) for k,t in g['basis'].items()}),gref)
        pieces=[]
        for k,V,coeff in zip(('X','Y'),ordered[2*j:2*j+2],(orig,flip)):
            current=cdr(S,'q',Reduction(S).reduce(rows(k)),k)
            # EERAD3 normalization for one ordering is twice that routing.
            expected=[a/2 for a in reference(V,coeff,'corrected')[0]]
            rec[k]=compare(current,expected)
            rec[k]['literal_single_ordering']=[mp.nstr(x/2,36) for x in reference(V,coeff,'raw')[0]]
            pieces.append(expected)
        rec['qq']=compare(cdr(S,'q',{k:decode(t) for k,t in q['basis'].items()}),
                        [x+y for x,y in zip(*pieces)])
        print(q['S'],max(rec[k]['max_scaled_error'] for k in ('gg','X','Y','qq')),flush=True)
        result['points'].append(rec)
    assert len(result['points'])==3
    return result

if __name__=='__main__':
    (ROOT/'results/v5cp_finite.json').write_text(json.dumps(run(),indent=2)+'\n')
