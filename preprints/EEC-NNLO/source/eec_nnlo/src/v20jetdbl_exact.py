"""Solve the single-pole part of the two-triple full-mass K3q;4 terms."""
from v20jetdbl_fast import compute,read,projected,layers
from v20jetdbl_stage import gamma_ratio
from v20jetdbl_run import multiply
from v20jetdbl import colors,results
from v20mzv import MZV
import sympy as s,json,sys,time

def assemble(T,cnt,vals,scope):
    norm=multiply(gamma_ratio((-1,),(1,1)),[8*(-1)**i for i in range(8)])
    def fill(row):
        values=multiply(row,norm)
        return dict(values=list(map(str,values)),numeric=[str(x.evalf(42))for x in values])
    by=[dict(k=k,J=j,c=colors[c],records=cnt[k,j,c,True],**fill(row))for (k,j,c),row in sorted(vals.items())]
    total=[sum(v[i]for v in vals.values())for i in range(8)]
    obj=dict(scope=scope,powers=list(range(-6,2)),**fill(total),terms=by)
    print('total',obj['numeric'],flush=True)
    return obj

DBL_COLORS=(0,1,2,4)
DBL_HELP='Only 0=FFF, 1=FFA, 2=FAA, 4=FAf have records for I=(7,11,15^k).'
def full(col=4,reverse=False):
    if col not in DBL_COLORS:raise ValueError(DBL_HELP)
    raw=read()
    T,cnt=projected(raw,col)
    keys=sorted({K for K,d,i in T})
    Z=MZV(7)
    order=(1,0,3,2)if reverse else (1,0,2,3)
    st=layers(Z,order)
    vals={}
    scope='I=(7,11,15^k) '+colors[col]+' with <=1 negative angular index. b=-epsilon, normalized K3q;4.'
    for ID in keys:
        H=compute(T,ID,st,Z,True)
        if col==4:
            k,J,c=ID
            saved=results/f'v20jetdbl_part{k}_{len(J)}.json'
            if not reverse:
                saved.write_text(json.dumps(list(map(str,H)))+'\n',encoding='utf8')
            elif saved.exists():
                check=json.loads(saved.read_text(encoding='utf8'))
                err=[s.expand(u-s.sympify(t))for u,t in zip(H,check)]
                assert not any(err),(ID,err)
                print('verified',ID,flush=True)
        vals[ID]=H
    obj=assemble(T,cnt,vals,scope)
    obj.update(order=order,omitted=sum(n for (k,j,c,yes),n in cnt.items()if not yes))
    path=results/('v20jetdbl_'+colors[col]+('_reverse'if reverse else '')+'.json')
    path.write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    return obj
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=DBL_HELP)
    parser.add_argument('col',type=int,nargs='?',default=4)
    parser.add_argument('order',nargs='?',choices=['reverse'])
    parser.add_argument('--reverse',action='store_true')
    args=parser.parse_args()
    if args.col not in DBL_COLORS:parser.error(DBL_HELP)
    full(args.col,args.reverse or args.order=='reverse')
