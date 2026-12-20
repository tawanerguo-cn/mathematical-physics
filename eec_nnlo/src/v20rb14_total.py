"""Verification and disjoint sum for the 14 masks with a triple of each type."""
from v20master_rr import root,read,colors
from decimal import Decimal,localcontext
import json
IDS=(54,83,127,138,179,243,302,335,361,367,379,384,497,585)

def summary():
    data={i:(e,len(t),{colors[c]for c,n,m,p,d in t})for i,e,t in read()if i in IDS}
    solved={}
    with localcontext()as context:
        context.prec=34
        total={c:[Decimal(0)]*7 for c in colors}
        for label in ('same2','heavy',83,497,302,384,'585_127',361,367,243,335):
            path=root/('results/v20recoil367.json' if label==367 else f'results/v20rb14_{label}.json')
            if not path.is_file():continue
            obj=json.loads(path.read_text(encoding='utf8'))
            assert obj['powers']==list(range(-6,1))
            assert sum(data[i][1]for i in obj['ids'])==obj['records']
            chk=obj['M1_checks_b043'][-1]['M1_relative']
            for i,m in zip(obj['ids'],obj['masks']):
                assert i not in solved and tuple(m)==data[i][0]
                key=','.join(map(str,m))
                co=obj['shapes'][key]['0.5']
                assert set(co)==data[i][2]
                scale=obj['scaled_shift'][key]
                err=max(chk[str(i)+'_'+c]for c in co)
                assert max(err,scale)<1.e-10
                solved[i]=dict(masks=m,count=data[i][1],b=co,scaled_shift=scale,M1_relative=err,source=path.name)
                for c,L in co.items():total[c]=[x+Decimal(y)for x,y in zip(total[c],L)]
    return dict(scope='Bare RR 1+4 only. Centre angle z=1/2. b=-epsilon. No other shapes or cuts.',
        powers=list(range(-6,1)),rows=solved,total=total,records=sum(t['count']for t in solved.values()),
        pending={i:dict(masks=e,count=n)for i,(e,n,c)in data.items()if i not in solved})

if __name__=='__main__':
    obj=summary()
    (root/'results/v20rb14_total.json').write_text(json.dumps(obj,indent=1,default=str)+'\n',encoding='utf8')
    print(obj['records'],obj['pending'],{c:str(v[-1])for c,v in obj['total'].items()})

