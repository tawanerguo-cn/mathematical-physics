from pathlib import Path
import json,sympy as s
base=Path(__file__).resolve().parents[1]/'results'
def subtotal(E):
    tags=[f'v20jpent_{E}_cut{i}'for i in [0,2,'3det0','3det1','3det2']]+[f'v20rvjet_FAf_{i}cut{E}'for i in ('p','i')]
    terms=[json.loads((base/(name+'.json')).read_text(encoding='utf8'))for name in tags]
    return {k:s.expand(sum(s.sympify(v.get(str(k),0)) for v in terms)) for k in range(-6,2)}
def run():
    vals={e:subtotal(e)for e in (7,14)}
    all0={k:s.expand(sum(v[k]for v in vals.values()))for k in range(-6,2)}
    output=dict(scope='FAf original N=(0,1,3,7,15) only. A3_RV_b before factor 16. Individual lower periods are not extra families.',E=vals,total=all0,K3q3_epsilon={k:16*(-1 if k%2 else 1)*a for k,a in all0.items()})
    (base/'v20jpent.json').write_text(json.dumps(output,indent=1,default=str)+'\n',encoding='utf8')
    print(all0)
if __name__=='__main__':run()

