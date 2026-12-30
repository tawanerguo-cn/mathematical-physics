"""Explicit one-triple plus total-mass periods through [epsilon]."""
from v20raycalc import *
from v20jetpath import search
from pathlib import Path
import gc

@lru_cache(None)
def choose(mask,p,J):
    I=(mask,15)
    F=search(I,p,J)
    G=[t for a,b,k,t in F if not a and min(t[:len(p)+1])>=4]
    if G:return G[0]
    if F and F[0][0]==0:return F[0][-1]
    raise NotImplementedError((mask,p,J))

@lru_cache(None)
def mzv(k):return MZV(k)

def at_path(key,col,path,show=False,scale=False,compact=False):
    I,p,J=key;d=len(path)
    assert d<=6
    V=run_case(I,p,J,path,mzv(d+2),d+2,show=show,col=col,scale=scale,compact=compact)
    H=normalise(V,d)
    index,={t[-1]for t in cases(col)[key]}
    return dict(id=index,I=I,edges=p,J=J,order=path,count=len(cases(col)[key]),scale=scale,compact=compact,
                b={str(i):str(v)for i,v in H.items()if v!=0})
def sumrows(T):
    V=defaultdict(int)
    for row in T:
        for i,z in row['b'].items():
            V[int(i)]+=sy.sympify(z)
    assert not any(sy.expand(v)for k,v in V.items()if k<-5)
    def key(i):return sy.expand(V[i]*(-1 if i%2 else 1))
    return dict(count=sum(l['count']for l in T),epsilon=[str(key(i))for i in range(-5,2)],
                values=[str(sy.N(key(i),40))for i in range(-5,2)])
def checkpoint_path(mask,col):
    """Keep the published FFf path. Split the other two case-fold aliases."""
    if not isinstance(col,int) or not 0<=col<len(colors):
        raise ValueError('colour index must be in 0..6')
    label=colors[col]
    token=f'{col}_{label}' if label in ('FFF','Fff') else label
    return results/f'v20jetline_{mask}_{token}.json'

def checkpoint_rows(path,mask,col):
    from v20casecheck import require_color
    if not path.exists():return []
    saved=json.loads(path.read_text(encoding='utf8'))
    require_color(saved.get('label'),colors[col],path)
    if saved.get('mask')!=mask:
        raise ValueError(f"{path}: expected mask={mask}, found {saved.get('mask')}")
    return saved['rows']

def run(mask=7,col=3,show=True):
    path=checkpoint_path(mask,col)
    table=checkpoint_rows(path,mask,col)
    keys=[k for k in cases(col)if k[0]in((mask,15),(mask,15,15))]
    keys.sort(key=lambda k:(len(k[1]),k[1],k[2],k[0]))
    seen={(tuple(q['I']),tuple(q['edges']),tuple(q['J']))for q in table}
    if len(seen)!=len(table) or not seen<=set(keys):
        raise ValueError(f'{path}: duplicated or foreign jetline records')
    for key in keys:
        if key in seen:continue
        I,p,J=key
        order=None if len(p)>1 else choose(mask,p,J)
        t=time.monotonic()
        print('start',key,order,flush=True)
        if order is None:
            from v20treecalc import evaltree
            v=evaltree(key,col,show)
        else:v=at_path(key,col,order,show=show)
        print('answer',key,v['b'],round(time.monotonic()-t,2),flush=True)
        table.append(v);seen.add(key)
        r=dict(label=colors[col],mask=mask,powers=list(range(-5,2)),complete=seen==set(keys),
               total=sumrows(table),rows=table)
        path.write_text(json.dumps(r,indent=2)+'\n',encoding='utf8')
        gc.collect()
    print('all',sumrows(table))
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='One-triple jet checkpoint; colour indices '+str(dict(enumerate(colors))))
    parser.add_argument('mask',type=int,nargs='?',default=7)
    parser.add_argument('col',type=int,nargs='?',choices=range(len(colors)),default=3)
    parser.add_argument('show',type=int,nargs='?',default=1)
    args=parser.parse_args()
    run(args.mask,args.col,args.show)
