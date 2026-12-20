"""CF(CA-2 CF) TF nf exchange piece only, in the dz convention."""
import json
from pathlib import Path
import subprocess
import functools
import mpmath as mp
from nlo import identical

ROOT=Path(__file__).resolve().parents[1]
SRC=ROOT/'src'/'exch.cpp'
BIN=ROOT/'build'/'exch'
OUT=ROOT/'results'
GRID=('0.01','0.05','0.1','0.25','0.5','0.75','0.9','0.95','0.99')

def build():
    if not BIN.exists() or SRC.stat().st_mtime>BIN.stat().st_mtime:
        BIN.parent.mkdir(exist_ok=True)
        subprocess.run(['c++','-O3','-std=c++17',str(SRC),'-o',str(BIN)],check=True)

def points(grid,n=40,power=5):
    build()
    if any(not 0<mp.mpf(x)<1 for x in grid): raise ValueError('requires 0 < z < 1')
    st=subprocess.run([str(BIN),str(n),str(power)],input='\n'.join(map(str,grid))+'\n',
                      text=True,check=True,capture_output=True)
    rows={}
    for x,line in zip(grid,st.stdout.splitlines(),strict=True):
        z,b,l,c,*v=map(mp.mpf,line.split())
        ref=identical(x)
        rows[str(x)]={'B':b,'B_exact':ref,'B_abs_dev':abs(b-ref),'log_integral':l,'C':c,
                      'B_terms':v[:4],'log_terms':v[4:]}
    return rows

def evaluate(z,L=0,n=40,power=5):
    """Numerical quadrature. Output coefficients of CF^2 f and CF CA f respectively."""
    row=points([z],n,power)[str(z)]
    c=row['C']-4*mp.mpf(L)*row['B_exact']/3
    return -2*c,c

def main():
    mp.mp.dps=38
    rows={}
    report={'normalization':'Born, dz, alpha_s/(2 pi), mu=Q, coefficient of CF (CA-2 CF) TF nf',
            'terms':['12+14','13','23+34','24'],'precision':'C++ long double, nlo 38 decimal digits',
            'runs':rows}
    prev=None
    for n,p in [(16,4),(28,5),(40,5),(52,5)]:
        r=points(GRID,n,p)
        if prev:
            for key in GRID:
                r[key]['C_abs_change']=abs(r[key]['C']-prev[key]['C'])
        print(n,p,'B error',mp.nstr(max(x['B_abs_dev'] for x in r.values()),6),
              'C changes',mp.nstr(max(x.get('C_abs_change',0) for x in r.values()),6),
              'C(1/2)',mp.nstr(r['0.5']['C'],16),flush=True)
        prev=r
        rows[f'n{n}_p{p}']=r
        (OUT/'exch.json').write_text(json.dumps(report,indent=2,default=str)+'\n')
    assert max(x['B_abs_dev'] for x in prev.values())<mp.mpf('2e-6')

if __name__=='__main__':
    main()
