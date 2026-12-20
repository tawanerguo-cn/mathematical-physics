"""Quantify the optional raw-trace j=5 block separately from lower b coefficients."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(890)
from v20vchi import *
from v20vchi_trace import grouped
import v20backm1rv_fast as fast
import v20backm1rv_euler as eu
import v20backm1rv_join as join
from v20vchi_sample import clear

def calculate():
    start=time.monotonic()
    D=grouped('extra')
    assert min(x.val()for x in D.values())>=3
    Q=join.pairtab(D)
    S={};J={}
    for t in range(1,13):
        E=fast.quick(D,t,1)
        assert all(x.val()>=2 for x in E.values())
        S[t]=eu.evaluate(E,1)
        J[t]=join.joint(Q,t,2)
        assert all(p==1 and x.is_Rational for (c,p),x in S[t].items())
        assert all(p==2 and x.is_Rational for (k,p),x in J[t].items()if x)
        clear()
        if t%4==0:print(t,len(S[t]),len(J[t]),round(time.monotonic()-start,2),usage(),flush=True)
    F,_=reconstruct(S,False);P,_=reconstruct(J,True)
    pieces,H=assemble(F,P)
    d=dict(scope='Additive contribution from raw b^5 traces. Already included in v20vchi_hardXY.',colors=colors,
         raw_terms=len(D),pair_terms=len(Q),pieces={k:pack(v)for k,v in pieces.items()},terms=pack(H))
    (DST/'v20vchi_extra.json').write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('raw trace change',d['terms'],flush=True)
if __name__=='__main__':calculate()
