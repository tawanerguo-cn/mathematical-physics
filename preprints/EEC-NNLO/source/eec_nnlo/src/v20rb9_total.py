"""Join the completed disjoint quartet shapes, retaining both validation metadata and source ids."""
from v20master_rr import root,read,kind,colors
from decimal import Decimal,localcontext
import json

def summary():
    ids={i:(e,len(t))for i,e,t in read()if kind(e)=='mass13'and i not in (68,189,193,451)}
    solved={}
    with localcontext()as context:
        context.prec=34
        total={c:[Decimal(0)]*7 for c in colors}
        for label in ('mass','one','439','253','257','448','281'):
            path=root/('results/v20pure281.json' if label=='281' else f'results/v20rb9_{label}.json')
            if not path.exists():continue
            obj=json.loads(path.read_text(encoding='utf8'))
            assert obj['powers']==list(range(-6,1))
            assert sum(ids[i][1]for i in obj['ids'])==obj['records']
            chk=obj['M1_checks_b043'][-1]['M1_relative']
            for i,m in zip(obj['ids'],obj['masks']):
                assert i not in solved and tuple(m)==ids[i][0]
                key=','.join(map(str,m))
                co=obj['shapes'][key]['0.5']
                scale=obj['scaled_shift'][key]
                err=max(chk[str(i)+'_'+c]for c in co)
                assert max(err,scale)<1.e-10
                solved[i]=dict(masks=m,count=ids[i][1],b=co,scaled_shift=scale,M1_relative=err,source=path.name)
                for c,L in co.items():total[c]=[x+Decimal(y)for x,y in zip(total[c],L)]
    return dict(scope='Bare RR 1+4 only. Centre angle z=1/2. b=-epsilon. No other shapes or cuts.',
        powers=list(range(-6,1)),rows=solved,total=total,records=sum(t['count']for t in solved.values()),
        pending={i:dict(masks=e,count=n)for i,(e,n)in ids.items()if i not in solved})

if __name__=='__main__':
    obj=summary()
    (root/'results/v20rb9_total.json').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
    print(obj['records'],obj['pending'],{c:v[-1]for c,v in obj['total'].items()})
