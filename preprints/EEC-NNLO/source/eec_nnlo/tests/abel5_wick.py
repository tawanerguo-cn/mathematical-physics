"""Exhaustive CDR equality between Clifford reduction and Wick expansion."""
from abel5 import ROOT,load
import subprocess,time,json
def test():
    start=time.time()
    exe=ROOT/'build/abel5_wick'
    exe.parent.mkdir(exist_ok=True)
    subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'src/abel5_wick.cpp'),'-o',str(exe)],check=True)
    raw=subprocess.check_output([str(exe)]).decode().splitlines()
    full={(name,int(code)):int(val) for name,code,val in (row.split() for row in raw)}
    def code(v,p):
        n=0
        for i,j in v:n=n*64+i*8+j
        return n*8+p
    reduced={(name,code(v,p)):c for name,terms in load()[1].items() for p,v,c in terms}
    assert full==reduced
    print(len(full),'integer terms agree for all D; expanded',24*2027025,'Wick pairings in',time.time()-start,'s')
if __name__=='__main__':test()
