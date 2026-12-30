from pathlib import Path
import sys, json
import sympy as s
import mpmath as m
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'src'))
from distribution import terms,action
import eec
m.mp.dps=45
f=lambda z:2+3*z+6*z*(1-z)
at=terms()
c=-m.mpf(71092151)/132300+296*m.pi**4/175+1390*m.pi**2/81+3115124*m.zeta(3)/11025
expect=c+7*m.mpf(str(at['total'].evalf(45)))/2
out={}
for n in [22,34]:
    pair=action(f,n=n,digits=18)
    out[str(n)]=dict(values=list(map(str,pair)),errors=[str(x-expect) for x in pair])
    print(n,*[m.nstr(x-expect,5) for x in pair],flush=True)
assert max(abs(x-expect) for x in pair)<m.mpf('2e-8')
L=s.Symbol('L')
u=terms(L,True);b=terms(L)
assert u['total']==0 and b['small']==u['small'] and b['back']==u['back']
for k in ['v0','v1']:assert s.expand(u[k]+b['total']/2-b[k])==0
out['endpoint_shift']={}
for z in ['1e-18','0.'+'9'*50]:
    with m.workdps(26):q=eec.leading_nf(z,24)['total']
    with m.workdps(110):r=eec.leading_nf(z,40,10)['total']
    err=max(abs(i/j-1) for i,j in zip(q,r))
    out['endpoint_shift'][z]=str(err)
    print(z,err,flush=True)
    assert err<m.mpf("1e-24")
(root/'results/nf2_action_test.json').write_text(json.dumps(out,indent=2))
