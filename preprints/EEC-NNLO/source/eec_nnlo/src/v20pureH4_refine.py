"""Extra orders only in sectors that dominate the z=3/4 stability test."""
from v20pureH4 import cell,store,load,json,sys
from v20virt_pedge import edge


def refine(part,n,m):
    z=.75
    ex=(1.14,1.02,1.64)
    name=f'v20pureH4_sector_{part}_{n}_{m}'
    path=store/(name+'.json')
    if path.exists():return load(name)
    row=cell(z,part,n,m,ex)
    base=float(edge(z,part,n,m,ex)[:,0].sum())
    face=load('v20virt_pedge')[str(z)]['continuum'][-1]['edges'][part][0]
    prev=load('v20pureH4_0.75_10_5')['cells'][part]
    value=row['value']-base+face
    res=dict(z=z,n=n,m=m,ex=ex,part=part,row=row,base=base,edge=face,cell=value,
             change_from_order_10=value-prev)
    path.write_text(json.dumps(res,indent=1,allow_nan=False)+'\n',encoding='utf8')
    return res


if __name__=='__main__':
    for p in sys.argv[3:]:
        print(refine(int(p),int(sys.argv[1]),int(sys.argv[2])),flush=True)
