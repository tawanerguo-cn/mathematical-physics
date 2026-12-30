"""Guarded packed engine build and low-order comparison."""
if __name__=='__main__':
    from v20rfseven_guard import install
    install(950)
from v20rpair_run5 import build,results,subprocess,sys,os,act,parse,json
from v20rpair_orbit import source
import sympy as sp
def compile5():
    exe=build/'v20rpair5pack.exe'
    subprocess.run(['g++','-O3','-std=c++17','-DV20RPAIR_N5','-DV20RPAIR_PACK',
                    'src/v20rpair_proj.cpp','-o',exe,'-lgmp'],check=True)
    return exe
def check():
    exe=compile5()
    test=build/'v20rpair_3.txt'
    if not test.exists():
        from v20rpair_fast import setup
        setup(3)
    f=build/'v20rpair_n3pack.out'
    subprocess.run([exe,test,'3',f,build/'v20rpair_axis.txt'],check=True)
    for sev,T in enumerate(parse(3,f)):
        y=act(3,T,sev)
        V=json.loads((results/f'v20rpair_3_schur_part3_{sev}.json').read_text())
        assert all(not sp.expand(z-sp.sympify(V[str(k)])) for k,z in y.items()),y
        print('packed vs n3 table',sev,y,flush=True)
if __name__=='__main__':check()
