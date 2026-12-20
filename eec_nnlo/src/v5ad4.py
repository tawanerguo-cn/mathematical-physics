"""Compare the D-layer four-parton integrand against independent CDR reduction."""
from pathlib import Path
from functools import lru_cache
import hashlib, os, re, shlex, shutil, subprocess, json
from amplitude_antenna import read_member
from v4q_ibp import F, D, load, Reduction
from v4q_finite import Evaluation, rat, mp
from v4b_tree import at
from ca3_spin import reference

ROOT=Path(__file__).resolve().parents[1]
WORK=ROOT/'build/v5ad'
VIRT_HASH='8588bb0bab37633e4ef760766fe07591358db8b9c8bc818fff9884693efa0432'
def fc():
    cmd=shlex.split(os.environ.get('FC','gfortran'))
    if not shutil.which(cmd[0]):
        cmd=shlex.split((ROOT/'refs/reference/compiler.txt').read_text())
    return cmd

def compile_code(code,name):
    WORK.mkdir(parents=True,exist_ok=True)
    (WORK/(name+'.f')).write_text(code)
    subprocess.run(fc()+['-ffixed-line-length-72','-O1','-freal-8-real-16','-c',name+'.f'],cwd=WORK,check=True)
    subprocess.run(['gcc',name+'.o','-l:libgfortran.so.5','-l:libquadmath.so.0','-lm','-o',name],cwd=WORK,check=True)
    return WORK/name

def loop_source():
    raw=read_member('src/Zqq/virtZQ.f')
    assert hashlib.sha256(raw).hexdigest()==VIRT_HASH
    text=raw.decode()
    code=text[text.index('      subroutine setup('):text.index('      function li2(')]
    code=code.replace('1.644934066848226d0','acos(-1d0)**2/6d0')
    code+=r'''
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
'''
    code+=re.search(r'^      function uc12\(.*?^      end\s*$',text,re.S|re.M)[0]+'\n'
    return code

def uc12():
    code=loop_source()+r'''
      program checkq
      implicit real*8(a-h,o-z)
      do
        read(*,*,end=100)a,b,c,d,e,f
        call setup(a,b,c,d,e,f)
        write(*,'(4(es46.36e3,1x))') uc12(1,2,4,8),uc12(2,1,4,8),
     .      uc12(1,2,8,4),uc12(2,1,8,4)
      enddo
 100  end
'''
    return compile_code(code,'checkq')

def numerical(program,points):
    data=''.join(' '.join(mp.nstr(rat(x),42) for x in S)+'\n' for S in points)
    out=subprocess.check_output([program],input=data,text=True)
    return [tuple(map(mp.mpf,line.split())) for line in out.splitlines()]

@lru_cache(None)
def selected():
    obj=load('q_kernel')
    obj['rows']=[row for row in obj['rows'] if row[0] in ('FFf','FAf')]
    return obj

def q_cdr(S):
    r=Reduction(S)
    ev=Evaluation(r)
    tab=r.reduce(selected())
    bare=ev.finite(tab['FFf'])/8+ev.finite(tab['FAf'])/4
    d=at(S,D)[3]
    d0,d1,d2=(rat(d[i]) for i in range(3))
    L,M=mp.log(rat(S[2])),mp.log(rat(S[3]))
    finite=((mp.mpf(19)/2-7*mp.pi**2/6-3*(L+M)/2+(L**2+M**2)/2)*d0+
            (3-L-M)*d1+2*d2)/4
    return bare, bare-11*d1/12+finite, d0

def q_ref(S,U):
    d=rat(at(S,D)[3][0])
    ls=list(map(lambda v:mp.log(rat(v)),S))
    return sum(U)/256+d*(mp.mpf(19)/8 - (2*ls[5]/3-mp.mpf(31)/9+3*sum(ls[1:5])/4)/4)

def run():
    mp.dps=55
    data=json.loads((ROOT/'results/v4q_finite.json').read_text())
    points=[tuple(map(F,row['S'])) for row in data['q']]
    vals=numerical(uc12(),points)
    result={'virt_sha256':VIRT_HASH,'q':[],'g':[]}
    for S,U in zip(points,vals):
        a,b,c,d,e,f=S
        B,H,T=q_cdr(S)
        B1,H1,T1=q_cdr((a,d,e,b,c,f))
        assert T==T1
        q0=(H+H1)/2
        q1=q_ref(S,U)
        print(S,'IBP',float(q0),'ref',float(q1),'delta/d',float((q0-q1)/T),'U',tuple(map(float,U)),flush=True)
        result['q'].append(dict(S=list(map(str,S)),cdr=mp.nstr(q0,35),reference=mp.nstr(q1,35),
                            scaled_error=float(abs(q0-q1)/(1+abs(q0)))))
    g=reference(True,True)
    bad=reference(True,False)
    for row in data['g']:
        S=tuple(rat(F(x)) for x in row['S'])
        q0=mp.mpf(row['finite']['FAf'])/4
        q1=g(*S)/4
        result['g'].append(dict(S=row['S'],cdr=mp.nstr(q0,35),reference=mp.nstr(q1,35),
                            original=mp.nstr(bad(*S)/4,35),scaled_error=float(abs(q0-q1)/(1+abs(q0)))))
    assert max(x["scaled_error"] for ch in "qg" for x in result[ch]) < 1.e-28
    return result
if __name__=='__main__':
    result=run()
    (ROOT/'results/v5ad4.json').write_text(json.dumps(result,indent=2)+'\n')
