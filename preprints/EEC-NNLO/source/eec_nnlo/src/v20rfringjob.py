"""NLP cycle checkpointing. The source ids are local to v20rfour."""
from v20rfring import *
from v20rfeuler import partition as parts
import gc,sys,traceback,json
def merged_ids(idx,c):
    if idx==164172:return (164,)if c==4 else (164,172)
    return (idx,)
def inputs(idx,c):
    if idx==164172:
        stack=[inputs(i,c)for i in merged_ids(idx,c)]
        assert all(q[:3]==stack[0][:3]for q in stack)
        return (*stack[0][:3],sum((t[3]for t in stack),[]))
    I,p,J,U=select(idx,c)
    if idx in (164,172,200):
        I,J,U=turn((I,p,J),U)
        p=(0,3,4)
        U=parts(I,J,U)[I,p,()]
        J=()
    return I,p,J,U
def entries():
    for (I,p,J,c),U in data().items():
        if len(p)==3:yield U[0][-1],c
def basis(idx):
    cols=[c for u,c in entries()if u==idx]
    H=defaultdict(lambda:[Q(0)]*len(cols))
    for i,a in enumerate(cols):
        for j,X,D,v,z in select(idx,a)[-1]:H[j,X,D][i]+=v
    A,r=Mat(list(H.values())).rref()
    piv=[next(i for i,x in enumerate(t)if x)for t in A.tolist()[:r]]
    return {c:{cols[i]:A[j,h]for j,i in enumerate(piv)if A[j,h]}for h,c in enumerate(cols)}
def chosen(idx,c):
    I,p,J,U=inputs(idx,c)
    for g,W in align(I,p,J,U):
        by=defaultdict(list)
        for row in W:by[-degree(I,g,row[1])].append(row)
        assert all(1<=j<=3 for j in by),by.keys()
        secs=(0,1)if g and g[0]in (3,5,12)else (None,)
        for sec in secs:yield I,g,sec,by
def fname(idx,c,ref=''):
    return results/f'v20rfring_{idx}_{c}{ref}.json'
def write(path,db):
    tmp=path.with_suffix('.part')
    tmp.write_text(json.dumps(db,indent=1)+'\n',encoding='utf8')
    tmp.replace(path)
def group(idx,c,show=True,ref='',engine=None,shift='y'):
    ctx.cap=15
    path=fname(idx,c,ref)
    db=json.loads(path.read_text(encoding='utf8'))if path.exists()else dict(id=idx,c=c,ids=merged_ids(idx,c),rows=sum(len(select(i,c)[3])for i in merged_ids(idx,c)),phases={})
    if 'b'in db:return db
    print('running',idx,c,flush=True)
    v=db['phases']
    if engine is None:
        def engine(D,E,order,face=None):return fastpush(D,E,order,show,face=face,limit=5)
    for I,g,sec,w in chosen(idx,c):
        k=str((g,sec))
        part=v.setdefault(k,dict(I=I,J=g,sector=sec))
        if part.get('done'):continue
        S,D,E=summed(I,g,sec,w,show)
        bad,order=report(S,D,E,show)
        part.update(order=order,terms=len(E),potential=bad)
        if 'raw'not in part:
            part['raw']=engine(D,E,order)if E else {}
            print('saved',k,'raw',part['raw'].get('-4'),flush=True)
            write(path,db)
        if bad:
            H,F=surface(S,D,E,shift)
            of=(2,6,4,0,7,8)if type(S)==TCycle else order0(H,tuple(i for i in S.active if i!=3))
            part.update(face_order=of,face_size=len(F))
            if 'div'not in part:
                part['div']=engine(H,F,of,0)if F else {}
                write(path,db)
            if 'correction'not in part:
                part['correction']=engine(H,F,of,1)if F else {}
                write(path,db)
        part.update(done=True,b=total([part['raw'],part.get('correction',{})]))
        write(path,db)
        del S,D,E;gc.collect()
    r=total(a.get('div',{})for a in v.values())
    assert not r,r
    db['b']=total(a['b'] for a in v.values())
    print('K',idx,c,db['b'].get('-4','0'),db['b'].get('-3','0'),flush=True)
    write(path,db)
    return db
def todo(idx=None):
    for i in sorted({v for v,c in entries()}):
        if idx and i not in idx:continue
        for c,m in basis(i).items():
            if list(m)==[c]:yield i,c
def main(args,**kwargs):
    guard(930)
    if args:
        for s in args:
            if '-'in s:group(*map(int,s.split('-')),**kwargs)
            else:
                for idx,c in todo({int(s)}):group(idx,c,**kwargs)
    else:
        for idx,c in todo():group(idx,c,**kwargs)
if __name__=='__main__':main(sys.argv[1:])
