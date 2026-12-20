from v20cycleforest import *
from v20jseven_path import check
from v20jthirteen import integral
ctx.cap=14
U=json.loads((results/'v20jetF13_partition.json').read_text(encoding='utf8'))
from v20jaf import key
table=[tuple(tuple(v[z])for z in ('I','p','J'))for v in U['rows']if v['owner']=='uvmaster']
from v20jetledger import read
from v20treecalc import *
undo=read('jetF13_af')
path=results/'v20jaf_other.json'
bank=json.loads(path.read_text(encoding='utf8'))['rows']if path.exists() else []
for k in sorted(table,key=lambda t:(len(t[1]),t)):
 if any(key(v)==k for v in bank):continue
 I,p,J=k
 try:v=record(k,4,cases(4)[k])
 except (AssertionError,NotImplementedError)as exc:print('skip',k,exc);continue
 v.update(edges=v['p'],count=v['terms'],id=cases(4)[k][0][-1])
 bank.append(v)
 print(k,v['count'],v['b'].get('-3',0),flush=True)
 z=dict(rows=bank)
 if len(bank)==len(table):
  z['total']=sumrows(bank)
  z['delta']=[str(sy.expand(sy.sympify(u)-sy.sympify(t)))for u,t in zip(z['total']['epsilon'],undo['combined'][0]['epsilon'])]
  print(z['delta'],flush=True)
 path.write_text(json.dumps(z,indent=2)+'\n',encoding='utf8')
