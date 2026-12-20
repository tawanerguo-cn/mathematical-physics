"""Assemble the flat-direction box faces directly in the chosen positive chart."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(930)
from v20rnags00_faces import *
from v20rvjet_rat import R,poch,b as beta
from flint import fmpq_poly as Poly,fmpq_series as Series,fmpq_mat as Mat
from operator import add
from v20r00_pack import plus


def compose(group=71):
    assert group==71
    N,E=list(groups())[group]
    T=defaultdict(int)
    profile=[];plan={}
    source=cached(N,E,group)
    assert sorted(set((c,P[0])for c,P,nu,u in source))==[(0,0),(1,0),(2,0),(6,0)]
    for c in (0,1,2,6):
        for j in (2,3):
            name=f'v20rnags00_{group}_{c}_0_p1f{j}a0'
            obj=json.loads((work/(name+'.json')).read_text(encoding='utf8'))
            assert (group,c,0,1,j,0)==tuple(obj[k]for k in ('group','color','n','p','face','fold'))
            assert obj['plan']==json.loads(json.dumps(best(mask(N,j),E)))
            plan[j]=obj['plan']
            for d,v in obj['b'].items():T[c,int(d)]+=s.sympify(v)
            profile.append([c,0,j,obj['profile']])
    out=[[colors[c],0,0,d,str(q)]for (c,d),v in sorted(T.items())if(q:=s.expand(v))]
    ids=[g for g,*_ in groups()[N,E]]
    doc=dict(N=N,E=E,plan=plan,ids=ids,limit=0,terms=sorted(out),profiles=profile)
    atomic(results/f'v20rmv_00_{group}_0.json',doc)
    report('sum',group,out)
if __name__=='__main__':compose()
