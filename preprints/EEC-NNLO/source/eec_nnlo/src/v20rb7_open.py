"""Public finite-b evaluator of the analytic open-angle solutions for the 7/11 sectors."""
from v20rb7_twin import inputs,compile2,transfer2,C,ctx
from v20rb7_total import GROUPS,ALL
from collections import defaultdict

def evaluator(label,entries):
    if label=='':
        from v20rb7_solve import compile_table,transfer
        table=compile_table(entries)
        def solve(h,t,N,angles,shift,reg):
            return transfer(h,t,N,angles,shift)
        return solve,table
    if label=='twin':return transfer2,compile2(entries)
    if label=='357':
        from v20rb7_compress import fastedge
        return fastedge,compile2(entries)
    if label=='twelve':
        from v20rb7_twelve import full12,total
        return total,full12(entries)
    if label=='cross':
        from v20rb7_cross import cross_table,cross
        return cross,cross_table(entries)
    if label=='equal':
        from v20rb7_equal import equal_table,equal
        return equal,equal_table(entries)
    if label=='48':
        from v20rb7_48 import full48,transfer48
        return transfer48,full48(entries)
    if label=='39':
        from v20rb7_handoff import handoff
        return handoff,compile2(entries)
    if label=='296':
        from v20rb7_296 import collapse,solve296
        return solve296,collapse(entries)
    if label=='329':
        from v20rb7_329 import compile329,skew
        return skew,compile329(entries)
    raise ValueError(label)

def prepare(ids):
    ids=tuple(ids)
    if len(set(ids))!=len(ids)or not ids or not set(ids)<=ALL:
        raise ValueError('Specify a nonempty list of distinct 7/11 shape IDs')
    source=inputs(ids)
    engines=[]
    for key,group in GROUPS.items():
        block=[t for t in source if t[0]in group]
        if block:engines.append(evaluator(key,block))
    return engines

def evaluate(engines,b,angles=('0.5',),N=240,precision=1080,shift='1e-18',reg='1e-19'):
    """Return the unrenormalized bare RR at b=-epsilon, by (shape,color)."""
    ctx.prec=precision
    h=C(1)+C(b).mid()
    names=tuple(map(str,angles))
    values={}
    for f,tab in engines:
        try:
            row=f(h,tab,N,names,shift,reg)
        finally:
            ctx.prec=precision
        assert not(set(values)&set(row))
        values.update(row)
    return values

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ids',type=int,nargs='+')
    parser.add_argument('--b',default='.043')
    parser.add_argument('--angle',nargs='+',default=['.5'])
    parser.add_argument('--steps',type=int,default=240)
    parser.add_argument('--precision',type=int,default=1080)
    args=parser.parse_args()
    vals=evaluate(prepare(args.ids),args.b,args.angle,args.steps,args.precision)
    for key,row in vals.items():
        for name,value in row.items():print(*key,name,value.str(18))

