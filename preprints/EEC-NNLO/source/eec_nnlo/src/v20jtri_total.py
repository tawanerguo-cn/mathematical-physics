"""Assemble exact epsilon coefficients without overlapping mask groups."""
from v20jtri_move import *
def read(label):
    return json.loads((results/f'v20jtri{label}.json').read_text(encoding='utf8'))
def total():
    values=defaultdict(lambda:[s.S.Zero]*7)
    records={}
    for c in (0,1,2,4):
        for (I,p,J),rows in cases(c).items():
            if I not in ((13,15),(13,15,15))or p not in ((1,3),(0,2)):continue
            if c==4 and p!=(1,3):continue
            idx=rows[0][-1]
            assert (c,idx)not in records
            records[c,idx]=dict(col=c,id=idx,I=I,p=p,J=J,records=len(rows),add_to_id=119 if idx==125 else idx)
    for c,i,r in read('_main')['by_group_b']+read('_move6')+read('_move7')+[[4,int(i),v]for i,v in read('')['by_group_b'].items()]:
        values[c,i]=[s.expand(x+s.sympify(y))for x,y in zip(values[c,i],r)]
    assert set(values)=={(c,row['add_to_id'])for (c,i),row in records.items()}
    assert sum(q['records']for q in records.values())==2039
    by={};terms=[]
    for (c,i),r in sorted(values.items()):
        assert not any(t.free_symbols for t in r)
        terms.append(dict(col=c,id=i,b=r))
    for c in (0,1,2,4):
        b=[s.expand(sum(w)) for w in zip(*(v for (k,j),v in values.items()if k==c))]
        e=[(-1)**(k+1)*v for k,v in enumerate(b)]
        count=sum(obj['records']for (k,i),obj in records.items()if k==c)
        by[c]=dict(records=count,b=b,epsilon=e,decimal=[str(s.N(x,34))for x in e])
        print('color',c,count,e,flush=True)
    return dict(scope='K3q;4 Born-normalized simultaneous D03,D13 or D02,D12, I=13,15^(n-1). Col=4 only the first pair. Entries 119 and 125 combined into 119.',
       colors=['FFF','FFA','FAA',None,'FAf'],powers=list(range(-5,2)),inputs=list(records.values()),by_group_b=terms,total=by)
if __name__=='__main__':
    (results/'v20jtri_total.json').write_text(json.dumps(total(),default=str,indent=1)+'\n',encoding='utf8')
