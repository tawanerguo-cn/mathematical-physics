from v20jseven_path import *
from v20jetsch import cases
import json
from v20jet4 import results
ctx.cap=15
Q0=json.loads((results/'v20jaf_matched.json').read_text(encoding='utf8'))
from v20treecalc import action,normalise,mzv,checkeq,vectors
from v20jthirteen import integral
from v20jseven_face import match
import sympy as sy
from v20jthirteen import Stage,coefficients,zero,compact,compact2
from v20jseven_forward import fast
from v20jetF13_pack import compress
from v20jthirteen_axes import axis
from v20jseven_face import top

def last_chart(k):
    # After r,s,c -> (r,s,c)/(1+u) the only unregulated ray is pure u.
    # First integrate y/x at fixed x+y and c/r at fixed r+c. The omitted
    # variable must be an energy, never one of the new dimensionless ratios.
    D,E,var=geometry(k,4,cases(4)[k],'squeeze')
    for pair in ((0,1),(2,9)):
        D,E=axis(D,E,pair,var)
    order=(1,9,3,0,11,4)
    assert any(not l and o==order for l,o,w in paths(D,var))
    a=check(D,E,order)
    assert a['bad']==[([0,0,0,0,0,-1],0,-1)],a
    H,F,V=top(D,E,var)
    last,face_order,cost=next(v for v in paths(H,V) if {1,9}<=set(v[1]))
    assert not check(H,F,face_order)['bad']
    residual=integral(H,{4:F},face_order,last,False)[4]
    assert not any(residual.values()),residual
    print('zero residue',face_order,len(F),flush=True)
    meta=dict(audit=a,face_order=face_order,face_terms=len(F),residue_zero=True)
    return D,E,order,meta

def packed(D,E,order):
    d=len(order);N=d+2
    Z=mzv(N);C=Z.base
    A=vectors(E,N)
    for i,j in enumerate(order):
        L=Stage(D,order[i:])
        A=compact2(compact(A,D),D) if len(A)>350 else A
        k=Set(D).lookup.get(L.x0)
        drop=k is None or all(u[k]>=0 for u in A)
        D,C=L.advance(C,Z,drop)
        print('stage',j,L.n,len(A),flush=True)
        if len(A)>500 and i<d-2:
            try:A=compress(A,L,False)
            except (AssertionError,ValueError):pass
            print('after pack',len(A),flush=True)
        assert L.n*len(A)<550000
        A=fast(A,L)
    return normalise(coefficients(sum(A.values(),zero(N+1,C.nrows())),C,Z,N),d)
import sys
save=results/'v20jaf_recheck.json'
out=json.loads(save.read_text(encoding='utf8')) if '--resume' in sys.argv and save.exists() else []
reference={base.key(r):r for r in Q0['rows']if 'face_match'in r}
assert len(reference)==6 and len(out)==len({base.key(v)for v in out})
for v in out:
 checkeq(v,reference[base.key(v)])
 assert all(sy.sympify(w)==0 for w in v['diff'].values())
for r in Q0['rows']:
 if 'face_match'not in r:continue
 k=base.key(r)
 if any(base.key(v)==k for v in out):continue
 corr={};meta={}
 if k==((7,15,15),(2,4),()):
  mode='squeeze-ratios-y/x-c/r'
  D,E,order,meta=last_chart(k)
 else:
  mode='reverse' if len(k[1])==1 else 'squeeze'
  D,E,var=geometry(k,4,cases(4)[k],mode)
  paths0=paths(D,var)
  order=paths0[0][1]
  audit=check(D,E,order)
  if audit['bad']:
   info,corr=match(D,E,var,order,audit)
   assert info['zero']
   print('corr',info.get('correction',{}),flush=True)
 print('try',k,order,len(E),flush=True)
 T=packed(D,E,order) if '--packed' in sys.argv else integral(D,{4:E},order,False,True)[4]
 T={str(i):str(sy.expand(z+corr.get(i,0)))for i,z in T.items()}
 d={i:sy.expand(sy.sympify(v)-sy.sympify(r['b'].get(i,'0')))for i,v in T.items()}
 print('done',k,d,flush=True)
 assert not any(d.values()) and not any(sy.sympify(w)for i,w in r['b'].items()if i not in T)
 out.append(dict(I=k[0],edges=k[1],J=k[2],b=T,order=order,mode=mode,diff={i:str(z)for i,z in d.items()},**meta))
 if '--resume'in sys.argv or len(out)==len(reference):
  tmp=save.with_suffix('.new')
  tmp.write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
  tmp.replace(save)
assert {base.key(v)for v in out}==set(reference)
print('all six FAf faces matched',sum(len(v['diff'])for v in out),flush=True)
