"""Assemble per-colour tables and recheck rational dependencies of the raw rows."""
import json
from collections import Counter,defaultdict
import sympy as sy
from v20jseven import (Q,COLS,cases,row,rank,key,base,domain,stored,results,sumrows)

LABELS=['FFF','FFA','FAA']
def verify_relation(k,c,V,U,db):
    x=defaultdict(Q,row(db[k][c]));value=defaultdict(int)
    for i,m in V['weights'].items():
        i=int(i);m=Q(m)
        assert i!=c and (k,i)in U
        for j,a in row(db[k][i]).items():x[j]-=m*a
        for j,t in U[k,i]['b'].items():value[j]+=sy.Rational(str(m))*sy.sympify(t)
    assert not any(x.values())
    for j in value.keys()|V['b'].keys():
        assert not sy.expand(value[j]-sy.sympify(V['b'].get(j,'0')))

def validate():
    D=domain();U=stored()
    assert set(U)<={(k,c)for k,v in D.items()for c in v}
    for (k,c),v in U.items():
        assert key(v)==k and v['count']==len(D[k][c]) and v['id']==D[k][c][0][-1]
        assert all(int(p)<=1 and (int(p)>=-5 or sy.sympify(u)==0)for p,u in v['b'].items())
        if v['method']=='linear':verify_relation(k,c,v,U,D)
        else:
            if v['method']=='nested':
                x,y=v['parts']
                assert x['J'][0]+2**v['leg']==y['J'][0]
                for j in set(x['b'])|set(y['b'])|set(v['b']):
                    assert not sy.expand(sy.sympify(x['b'].get(j,'0'))-sy.sympify(y['b'].get(j,'0'))-sy.sympify(v['b'].get(j,'0')))
            for w in v.get('parts',[v]):
                if w['audit']['bad']:
                    f=w['u_face']
                    assert f['zero'] and not f.get('audit',{}).get('bad')
    return D,U

def run():
    D,U=validate()
    summary={}
    for c in COLS:
        rows=[v for (k,d),v in sorted(U.items())if d==c]
        missing=[dict(I=k[0],edges=k[1],J=k[2],count=len(w[c]))for k,w in D.items()if c in w and (k,c)not in U]
        label=LABELS[c]
        z=dict(label=label,mask=7,powers=list(range(-5,2)),complete=not missing,
          total=sumrows(rows),rows=rows)
        H=dict(expected_groups=sum(c in T for T in D.values()),computed_groups=len(rows),
          expected_records=sum(len(T.get(c,()))for T in D.values()),computed_records=z['total']['count'],
          methods=Counter(r['method'].lower()for r in rows),rays=sum(r.get('audit',{}).get('rays',0)for r in rows),
          signed_last=sum(bool(r.get('last')) for u in rows for r in u.get('parts',[u])),
          face_checks=sum('u_face'in r for u in rows for r in u.get('parts',[u])),
          face_corrections=sum(bool(r.get('u_face',{}).get('correction'))for u in rows for r in u.get('parts',[u])),
          complete=not missing,missing=missing)
        summary[label]=H
        print(label,H['computed_groups'],H['computed_records'],H['complete'],z['total']['values'])
        (results/('v20jseven_'+label+'.json')).write_text(json.dumps(z,indent=1)+'\n',encoding='utf8')
    (results/'v20jseven_coverage.json').write_text(json.dumps(summary,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':run()
