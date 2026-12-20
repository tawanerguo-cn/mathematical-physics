import sbox3 as s
from phase_mom3 import mp,ROOT,rat
import singlet_born,singlet_box as original
import json
from itertools import combinations
from math import prod
def kin(p):
    return [2*(u[0]*v[0]-mp.fsum(v[i]*u[i] for i in (1,2,3))) for u,v in combinations(p,2)]
def polynomial(poly,x):
    return mp.fsum(rat(c)*prod(t**int(i) for t,i in zip(x,p) if i) for p,c in poly.terms())
def get(x):
    h={k:polynomial(q,x) for k,q in s.P.items()}
    f={'one':mp.one}
    v,e,w,r,u=[h[k] for k in 'vewru']
    f['I']=original.triangle(v,e,w)
    f['E']=original.easy(r,u,v,w)
    for k in 'ru':
        f['B'+k]=original.hard(e,h[k],v,w,f['I'])
        for j in 'vw':
            f['L0'+k+j]=original.L0(h[k]/h[j])
            f['L1'+k+j]=original.L1(h[k]/h[j])
    for k in 'veruw':f['ln'+k]=mp.log(h[k])
    return h,f
def calc(x,coef):
    h,f=get(x)
    return mp.fsum(polynomial(q,x)*f[k]/prod(h[j]**m for j,m in d.items()) for k,(q,d) in coef.items())
def event(i):
    p=[[mp.mpf(float(t)) for t in row] for row in singlet_born.sample(i)]
    for j in (1,2,3):p[3][j]=-sum(q[j] for q in p[:3])
    for q in p:q[0]=mp.sqrt(mp.fsum(t*t for t in q[1:]))
    w=mp.fsum(q[0] for q in p)
    return [[v/w for v in q] for q in p]
def run():
    mp.dps=64
    coef=s.read()
    out=[]
    for i in (2,5,6,8,11,12,37,45,98,120):
        p=event(i);x=kin(p)
        q=calc(x,coef);v=original.kernel(p)
        err=abs((q-v)/(1+abs(v)))
        row={'seed':i,'scalar':mp.nstr(q,40),'spin':mp.nstr(v,40),'scaled_error':float(err)}
        print(i,mp.nstr(q,12),mp.nstr(v,12),mp.nstr(err,6),flush=True)
        out.append(row)
    (ROOT/'results/sbox3_check.json').write_text(json.dumps(out,indent=2)+'\n')
    assert max(r['scaled_error'] for r in out)<1e-40
if __name__=='__main__':run()
