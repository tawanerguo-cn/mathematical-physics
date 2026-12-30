"""Independent check of the E 4q finite term and its charge relabelling."""
from pathlib import Path
from itertools import permutations,product
from collections import defaultdict
from math import prod
from functools import lru_cache
from hashlib import sha256
import json,re,subprocess
from amplitude_antenna import read_member
from v4q_poles import bq,traces,born,spin
from v4q_ibp import EDGES,POINTS,point,Reduction,EPS,load
from v4q_finite import Evaluation,mp,rat
from v4b_tree import C,at,relabel
from v5ad4 import fc,numerical,VIRT_HASH

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v5dp'
ANTS='fbfc353ece02bda146c3a84823b645d66170955000c093da0d3790ef282ad5bc'
SIG='d9a7c88a564f86b4ad1f819f9595980afa46aae776c0c067c8f71d532a7c00f0'
Cperm=(1,0,3,2)


def fortran(file,digest):
    # A prior nf^2 benchmark patches its own expanded working tree.
    # Always use the pinned originals here, even when that tree exists.
    import tarfile
    with tarfile.open(ROOT/'refs/reference/eerad.tar.gz') as tar:
        member,=[s for s in tar.getnames() if s.endswith('/'+file)]
        data=tar.extractfile(member).read()
    assert sha256(data).hexdigest()==digest
    return data.decode()

def tree_proof():
    # Compare C40 with the spin traces for both X and Y, separately,
    # after reinstating the dimensionful invariants by homogeneity.
    ants=fortran('src/core/ants.f',ANTS)
    src=ants.split('      real(8) function C40(')[1].split('      return')[0]
    lines=[]
    for L in src.splitlines()[1:]:
        if not L.strip() or L[0]!=' ':continue
        if L[5]==' ':lines.append('')
        lines[-1]+=L[6:72].replace(' ','')
    assert lines[-1]=='C40=-wt/2.d0/s1234**2'
    table={}
    for k,perm in [('X',(0,1,2,3)),('Y',Cperm)]:
        pieces=defaultdict(lambda:C.constant(0))
        sub={'y'+str(i+1)+str(j+1):g for (i,j),g in zip(EDGES,relabel(C.gens(),perm))}
        for line in lines[lines.index('wt=0d0')+1:-1]:
            assert line.startswith('wt=wt+')
            den=[]
            def repl(m):
                den.extend([sum(1<<perm[int(i)-1] for i in m[1])]*int(m[2]))
                return '1'
            poly=re.sub(r'y(\d+)\*\*\(-([12])\)',repl,line[6:])
            assert re.fullmatch('[0-9y+*()-]+',poly)
            assert len(den)==4
            val=eval(poly,{'__builtins__':{}},sub)
            assert val.total_degree()==3
            pieces[tuple(sorted(den))]-=val/2
        table[k]=len(pieces)
        for i,j in product((1,-1),repeat=2):
            w,ds=traces(born(i),k,j)
            g=sum(c*4**int(E[0])*prod(v**int(a) for v,a in zip(C.gens(),E[1:7]))
                  for E,c in spin(w).terms())
            pieces[ds]+=g/16
        assert not any(pieces.values())
    sig=fortran('src/Zqq/sigZQ.f',SIG)
    compact=''.join(L[6:72].replace(' ','') for L in sig.splitlines() if L.startswith(' '))
    assert 'treeC40=1d0/2d0*(C40(s12,s13,s14,s23,s24,s34)+C40(s34,s24,s23,s14,s13,s12))' in compact
    assert 'ee2y=-10d0/9d0+2d0/3d0*dlog(s34)' in compact
    assert '-4d0/cn*treeC40*(one+(as/2d0/pi)*(cn*ee2x-1d0/cn*ee4x+2d0*tr*ee2y))' in compact
    return table

@lru_cache(None)
def parts():
    obj=load('q_kernel')
    direct=[]
    vacuum=[]
    for r,labels in zip(obj['rows'],obj['labels']):
        if r[0]!='FFf':continue
        if all(k=='D' for _,k,_ in labels):
            direct.append(r)
        else:
            assert all(name in ('quarkL','quarkR') and k in ('X','Y') for name,k,_ in labels)
            vacuum.append(r)
    assert len(vacuum)==8
    return dict(rows=direct),dict(rows=vacuum)

def weight(L):return mp.mpf(5)/18-L/6

def check_vacuum(S):
    # Re-reduce the 8 actual self-energy interference rows with no pole prediction.
    r=Reduction(S)
    x=bq(r)[1]
    calc=r.reduce(parts()[1])['FFf']
    assert set(calc)=={(0,12)}
    a,b=calc[0,12]
    assert a*(3-2*EPS)==-4*b*(1-EPS)*x
    assert 2*x[0]==at(S)[-1]+at(relabel(S,Cperm))[-1]
    val=-Evaluation(r).finite(calc)/8-rat(x[1])/6
    expected=weight(mp.log(rat(S[5])))*rat(x[0])
    assert abs(val-expected)<mp.mpf('1e-43')*(1+abs(expected))
    return val

def average(S,all_ibp):
    perms=[relabel(S,P) for P in permutations(range(4))]
    assert all(relabel(tuple(range(6)),P)!=tuple(reversed(range(6))) for P in permutations(range(4)))
    C4={v:rat(at(v)[-1])/2 for v in perms+[s[::-1] for s in perms]}
    old=fix=raw=mp.mpf(0)
    for v in perms:
        w=weight(mp.log(rat(v[5])))
        old+=w*(C4[v]+C4[v[::-1]])
        fix+=w*(C4[v]+C4[relabel(v,Cperm)])
        raw+=check_vacuum(v) if all_ibp else 2*w*C4[v]
    assert abs(raw-fix)<mp.mpf('1e-42')
    assert abs(raw-old)>mp.mpf('.01')
    return [z/24 for z in (raw,old,fix,raw-old)]

def uab12():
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
      program checkqe
      implicit real*8(a-h,o-z)
      do
        read(*,*,end=100)a,b,c,d,e,f
        call setup(a,b,c,d,e,f)
        write(*,'(8(es46.36e3,1x))') ua12(1,2,4,8),ua12(2,1,4,8),
     .      ua12(1,2,8,4),ua12(2,1,8,4), ub12(1,2,4,8),ub12(2,1,4,8),
     .      ub12(1,2,8,4),ub12(2,1,8,4)
      enddo
 100  end
"""
    for k in 'ab':
        code+=re.search(r'^      function u'+k+r'12\(.*?^      end\s*$',text,re.S|re.M)[0]+'\n'
    WORK.mkdir(exist_ok=True,parents=True)
    (WORK/'checkqe.f').write_text(code)
    subprocess.run(fc()+['-ffixed-line-length-72','-O1','-freal-8-real-16','-c','checkqe.f'],cwd=WORK,check=True)
    subprocess.run(['gcc','checkqe.o','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o','checkqe'],cwd=WORK,check=True)
    return WORK/'checkqe'

def q_direct(S):
    r=Reduction(S)
    ev=Evaluation(r)
    bare=-ev.finite(r.reduce(parts()[0])['FFf'])/8
    d=bq(r)[0]
    d0,d1,d2=(rat(d[i]) for i in range(3))
    L,M=mp.log(rat(S[0])),mp.log(rat(S[5]))
    ins=-((mp.mpf(19)/2-7*mp.pi**2/6-3*(L+M)/2+(L**2+M**2)/2)*d0+
            (3-L-M)*d1+2*d2)/4
    return bare+ins,d0

def run():
    mp.dps=55
    result=dict(virt=VIRT_HASH,ants=ANTS,sig=SIG,exact_denominators=tree_proof(),points=[])
    points=[point(v) for v in POINTS]
    vals=numerical(uab12(),points)
    for S,U in zip(points,vals):
        a,b,c,d,e,f=S
        B,T=q_direct(S)
        B1,T1=q_direct((a,d,e,b,c,f))
        assert T==T1
        L,M=mp.log(rat(a)),mp.log(rat(f))
        ref=-(2*sum(U[:4])+sum(U[4:]))/256-T*(mp.mpf(19)/8+3*(M-L)/8)
        cdr=(B+B1)/2
        error=abs(cdr-ref)/(1+abs(cdr))
        assert error<mp.mpf('1e-27')
        stats=average(S,True)
        names=('cdr','literal','relabelled','cdr_minus_literal')
        result['points'].append(dict(S=list(map(str,S)),direct=dict(cdr=mp.nstr(cdr,35),
                ref=mp.nstr(ref,35),scaled_error=float(error)),
                exchange_S4={k:mp.nstr(val,35) for k,val in zip(names,stats)}))
    return result

if __name__=='__main__':
    out=run()
    (ROOT/'results/v5dp_exchange.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Verified direct terms and reduced 8 exchange rows at 3 x 24 routings.')
