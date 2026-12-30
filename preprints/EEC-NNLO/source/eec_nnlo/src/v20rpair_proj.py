"""Exact high poles using the sparse C++ recurrence.  All weights are scaled integers."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(930)
from v20rpair_euler import *
from v20rpair_fast import setup,build
import subprocess,sys
from math import factorial
def work(n,c,redo=False):
    exe=build/'v20rpair_proj.exe'
    file=build/f'v20rpair_proj{n}_{c}.txt'
    axis=build/'v20rpair_axis.txt'
    if not axis.exists():__import__('v20rpair_axis').make()
    t=build/f'v20rpair_{n}.txt'
    if not t.exists():setup(n)
    if redo or not file.exists():
        tmp=file.with_suffix('.part')
        subprocess.run([exe,t,str(c),tmp,axis],check=True)
        tmp.replace(file)
    return file
def parse(n,file):
    out=[{},{}]
    with file.open('r',encoding='ascii')as f:
        base,step=map(int,next(f).split())
        D=[base*step**i*2520*32*factorial(n-1)**2 for i in range(5)]
        for row in f:
            J,k,x,y,z,*v=map(int,row.split())
            P0=tuple(sorted((ident(u),m) for u,m in zip((a,a+1,a-1),(x,y,z))if m))
            seq=Series([Q(h,d) for h,d in zip(v,D)],prec=NQ)
            # Move every entry up three places; cap retained is weight four.
            out[J][P0,k]=seq*Series([0,0,0,1],prec=NQ)
    return out
@lru_cache(None)
def small(sev):
    G=chain(sev)
    return Integrals(G,start(G,4))
def resolve(n,c,check=False):
    V=work(n,c)
    for sev,T in enumerate(parse(n,V)):
        print('terminal',n,c,sev,len(T),flush=True)
        if not T:
            assert n<=2 or c==5
            continue
        out=small(sev).contract(T)
        val=norm(n,sev,{k-3:v for k,v in out.items()if k>=-3})
        print('poles',val,flush=True)
        path=results/f'v20rpair_pole{n}_{c}_{sev}.json'
        if check or n<4:
            ref=results/f'v20rpair_{n}_schur_part{c}_{sev}.json'
            old=json.loads(ref.read_text())
            d={k:s.expand(v-s.sympify(old[str(k)]))for k,v in val.items()}
            print('delta',d,flush=True)
            assert not any(d.values())
        else:
            path.write_text(json.dumps(val,default=str,indent=2)+'\n',encoding='utf8')
if __name__=='__main__':
    n=int(sys.argv[1])
    for c in map(int,sys.argv[2:]):resolve(n,c)
