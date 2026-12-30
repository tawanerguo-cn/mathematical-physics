"""Stress the smallest-volume boxes, including nearly coalescing mixed lines."""
from v20ab_rrmoment import *
def check():
    out=[]
    for z in [.5,.99]:
        with ctx.workdps(150):
            for k in ['PP','PG','GP','PS','SS']:
                which=min(sectors(z,[k]),key=lambda v:float(prod(b-a for a,b in v[3])))
                kind,bits,e,q=which
                row,dps=stable_sector(k,z,bits,e,q,1)
                out.append(dict(z=z,kind=k,bits=bits,M=e['M'],n=1,dps=dps,fp=row[0].str(14)))
                print(z,k,dps,row[0].str(9),flush=True)
    (ROOT/'results/v20ab_rrguard.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
if __name__=='__main__':check()
