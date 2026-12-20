from v20jaf import *
from v20rayaudit import audit
from v20fraction import FractionChart
from v20jseven_face import match
ctx.cap=15
def repair():
 T=[];F=[];delta=defaultdict(int)
 for m in ['star','transfer','fraction','last']:
  data=json.loads((results/f'v20jaf_{m}.json').read_text())
  for h in data['rows']:
   K=key(h)
   kind={'star':Star,'transfer':Geometry,'fraction':FractionChart,'last':FractionChart}[m]
   R=kind(*K)
   D,E=R.lean(R.expression(4))
   order=h['forest'][0] if 'forest'in h else h['order']
   V=audit(D,E,order,False)
   bad=[(v,a,b)for v,a,b in V if not a and b<=0]
   h.update(rays=len(V),possible_faces=bad)
   if bad:
    print("face",K,order,bad,flush=True)
    info,corr=match(D,E,R.vars,order,dict(bad=bad))
    assert info['zero']
    h['face_match']=info
    h['before_match']=h['b'].copy()
    for i,q in corr.items():
     delta[i]+=q
     h['b'][str(i)]=str(sy.expand(sy.sympify(h['b'].get(str(i),'0'))+q))
    F.append(K)
    print('correction',info.get('correction',{}),flush=True)
   T.append(h)
 total=sumrows(T)
 assert total['count']==4010
 d={str(i):str(sy.expand(q))for i,q in delta.items()if sy.expand(q)}
 out=dict(rows=T,powers=list(range(-5,2)),total=total,faces=F,correction=d)
 (results/'v20jaf_matched.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8')
 print(d,flush=True)
 return out
if __name__=='__main__':repair()
