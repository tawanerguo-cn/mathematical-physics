"""Guarded packed engine build and low-order comparison."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
from v20rpair_run5 import build,results,subprocess,sys,os,act,parse,json
from v20rpair_orbit import source
import sympy as sp
def compile5():
    mode=os.environ.get('V20RPAIR_MODE','det')
    assert mode in ('hold','support','det')
    hold=mode in ('hold','support')
    exe=build/f'v20rpair5{mode}.exe'
    subprocess.run(['g++','-O3','-std=c++17','-DV20RPAIR_N5','-DV20RPAIR_PACK','-DV20RPAIR_DET',
                    *(['-DV20RPAIR_HOLD'] if hold else []),
                    *(['-DV20RPAIR_SUPPORT'] if mode in ('support') else []),
                    'src/v20rpair_proj.cpp','-o',exe,'-lgmp'],check=True)
    return exe
def check():
    exe=compile5()
    test=build/'v20rpair_3.txt'
    if not test.exists():
        from v20rpair_fast import setup
        setup(3)
    from v20rpair_det import moments
    from v20rpair_fast import padded
    q=build/'v20rpair_dtest.txt'
    with q.open('w',encoding='ascii')as m,test.open('r',encoding='ascii')as g:
        n,k=map(int,next(g).split());assert n==3
        for _ in range(k):next(g)
        opts=[(w,*t,padded(u*2))for w in range(3)for t,u in moments(3,w).items()]
        print(3,len(opts),file=m)
        for w,i,l,j,t,a,b in opts:print(w,i,l,j,t,*a,*b,file=m)
        for row in g:m.write(row)
    test=q
    f=build/'v20rpair_n3det.out'
    subprocess.run([exe,test,'3',f,build/'v20rpair_axis.txt'],check=True)
    for sev,T in enumerate(parse(3,f)):
        y=act(3,T,sev)
        V=json.loads((results/f'v20rpair_3_schur_part3_{sev}.json').read_text())
        assert all(not sp.expand(z-sp.sympify(V[str(k)])) for k,z in y.items()),y
        print('integrated vs n3 table',sev,y,flush=True)
if __name__=='__main__':check()
