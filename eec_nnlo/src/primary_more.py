from primary_match_moment import *
from multiprocessing import Pool
def calc_one(j):
    arr={}
    for ch in ['E20','E11']:
        expr=outer(calc('zz'+str(j),ch))
        val=numerical(expr,dps=44) if expr.free_symbols else expr.evalf(38)
        arr[ch]=dict(expression=str(expr),value=float(val),precise=str(val))
        print(j,ch,val,flush=True)
    corr=[2*correction(n,j) for n in [144,280,496]]
    d3=-48*(arr['E20']['value']+arr['E11']['value'])+corr[-1]
    return dict(catani=arr,D3=d3,corrections=corr)
def xmom(pair):return xmoment(*pair,more=True)
if __name__=='__main__':
    with Pool(4) as p:
        vals=p.map_async(calc_one,[1,2])
        xs=p.map(xmom,[(32,16),(48,22),(64,26)])
        print(xs,flush=True)
        d=dict(exchange=xs,D=vals.get())
    (ROOT/'results/primary_more.json').write_text(json.dumps(d,indent=2)+'\n')
