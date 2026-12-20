"""Single-threaded coefficient runs with per-chart checkpoints."""
from v20cmab_real import *
from v20rfguard import guard
from pathlib import Path
def run(kind,n,scale=1,power=1,dep=8,suffix='',new=False):
    label=kind if kind!='g'else 'gluon'
    target=ROOT/'results'/('v20cmab_'+label+'_'+str(n)+suffix+'.json')
    st=perf_counter()
    tab=charts(kind)
    rows=[]
    if target.exists()and not new:
        old=json.loads(target.read_text(encoding='utf8'))
        assert old['config']==[kind,n,scale,power,dep]
        rows=old['values']
    for i,z in enumerate(tab):
        if i<len(rows):continue
        G=Grid(z,n,scale,power)
        if kind=='H':a=virtual(G)
        elif kind=='T':a=transfer(G)
        elif kind=='P':a=primary(G,dep)
        else:a=mixed(G,kind,dep)
        if not np.isfinite(a).all():raise ArithmeticError((kind,i))
        rows.append(np.array(a).tolist())
        if (i+1)%15==0 or i+1==len(tab):
            val=np.sum(rows,axis=0)
            out=dict(config=[kind,n,scale,power,dep],charts=len(tab),count=len(rows),orders=list(range(-7,1)),values=rows,total=val.tolist())
            target.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n',encoding='utf8')
            print(kind,n,i+1,len(tab),round(perf_counter()-st,2),val[:,-1],flush=True)
    print(np.sum(rows,axis=0)[:,-5:],flush=True)
    return np.asarray(rows)
if __name__=='__main__':
    guard(920)
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('parts')
    p.add_argument('N',type=int,nargs='+')
    p.add_argument('--scale',type=float,default=1)
    p.add_argument('--power',type=int,default=1)
    p.add_argument('--dep',type=int,default=8)
    p.add_argument('--suffix',default='')
    p.add_argument('--new',action='store_true')
    a=p.parse_args()
    for n in a.N:
        for part in a.parts:run(part,n,a.scale,a.power,a.dep,a.suffix,a.new)

