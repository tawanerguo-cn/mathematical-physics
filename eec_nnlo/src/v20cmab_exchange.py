"""Exchange C moment by Dalitz integration and by the fixed-angle chart."""
from v20cmab_sum import read,write,root,dest,moment
import subprocess,time
def build():
    p=root/'build/v20cmab/cross.exe'
    p.parent.mkdir(exist_ok=True,parents=True)
    src=root/'src/v20cmab_exchange.cpp'
    if not p.exists()or p.stat().st_mtime<max(src.stat().st_mtime,(root/'src/exch.cpp').stat().st_mtime):
        subprocess.run(['g++','-O3','-std=c++17',str(src),'-o',str(p)],check=True)
    return p
def calc(seq):
    p=build()
    old=read('v20cmab_exchange')['rows']if (dest/'v20cmab_exchange.json').exists()else[]
    B=float(moment('Bqq'))
    for n,pow in seq:
        for mode in [0,1]:
            if any([n,pow,mode]==y['config']for y in old):continue
            tic=time.time()
            b,l,c=map(float,subprocess.check_output([str(p),str(n),str(pow),str(mode)],text=True).split())
            old.append(dict(config=[n,pow,mode],B=b,logs=l,X=c,B_diff=b-B))
            complete=sorted(set(tuple(v['config'][:2])for v in old if v['config'][2]==1))
            group=[v for v in old if complete and tuple(v['config'][:2])==complete[-1]]
            d=dict(order='[n,power,method], 0 Dalitz 1 angle',rows=old,B_exact=B)
            if group:
                d.update(value=group[0]['X'],cross_difference=group[0]['X']-group[1]['X'])
            write('v20cmab_exchange',d)
            print(n,pow,mode,round(time.time()-tic,2),b-B,c,flush=True)
if __name__=='__main__':
    import sys
    calc([(int(v),5)for v in sys.argv[1:]]or[(14,5),(18,5),(24,5)])

