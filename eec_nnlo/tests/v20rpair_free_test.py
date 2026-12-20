"""Cross the closed Gauss reduction against the earlier Schur expansion."""
if __name__=='__main__':
    import v20rfseven_guard as guard
    guard.install(950)
from v20rpair_free import run,rows,results,colors,sp,json
from v20rpair_run5 import build,expansion2,padded,factorial,subprocess,parse,act,sys
def direct(n):
    exe=build/'v20rpair5.exe'
    if not exe.exists():
        subprocess.run(['g++','-O3','-std=c++17','-DV20RPAIR_N5',
                        'src/v20rpair_proj.cpp','-o',exe,'-lgmp'],check=True)
    inp=build/f'v20rpair_free_{n}.txt'
    g=factorial(n-1)
    L=[(E,m,c,n-n0,v) for (E,m,c,n0),v in rows().items()if n>=n0]
    if not L:return {}
    cols=sorted(set(c for E,m,c,w,v in L))
    with inp.open('w',encoding='ascii')as f:
        W=sorted(set(w for E,m,c,w,v in L))
        print(n,sum(len(expansion2(n,w))for w in W),file=f)
        for w in W:
            for (i,l,j,t,p),z in expansion2(n,w).items():
                print(w,i,l,j,t,*p,*padded(z*g),file=f)
        for E,m,c,w,v in sorted(L):
            print(c,*E,*([0]*(6-len(E))),*m,0,0,0,w,*padded(v*32*g),file=f)
    out={}
    for c in cols:
        p=build/f'v20rpair_free_{n}_{c}.out'
        tmp=p.with_suffix('.part')
        subprocess.run([exe,inp,str(c),tmp,build/'v20rpair_axis.txt'],check=True)
        tmp.replace(p)
        for j,T in enumerate(parse(n,p)):
            if T:out[f'{colors[c]}.{4+j}']=act(n,T,j)
    return out
def check(stop=3):
    suffix='series' if '--series' in sys.argv else 'all'
    new=json.loads((results/f'v20rpair_free_{suffix}.json').read_text(encoding='utf8'))
    counts=[]
    for n in range(1,stop+1):
        test=new['A'][str(n)];reference=direct(n)
        m=0
        for key in set(reference)|set(test):
            for k in range(-6,-1):
                u=reference.get(key,{}).get(k,0)
                v=sp.sympify(test.get(key,{}).get(str(k),'0'))
                assert not sp.expand(u-v),(n,key,k,u,v)
                m+=1
        counts.append(m)
        print('free cross',n,m,flush=True)
    (results/'v20rpair_free_test.json').write_text(json.dumps(dict(stop=stop,counts=counts),indent=2)+'\n',encoding='utf8')
if __name__=='__main__':check(int(sys.argv[1])if len(sys.argv)>1 else 3)
