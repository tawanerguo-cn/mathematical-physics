"""Spectral evaluation of the convergent log-moment series in derivations/si3cut.md."""
from si3spectrum import build,ROOT,input_table,serialize
import subprocess,math,time,sys,json
from mpmath import mp
from functools import lru_cache
binary=build/'si3series'
@lru_cache(None)
def nodes(n):
    # Exact integer polynomial coefficients, with MP summation for moments
    polys=[[1],[-1,2]]
    while len(polys)<n:
        p=polys[-1];q=polys[-2]
        polys.append([4*a-2*b-c for a,b,c in zip([0]+p,p+[0],q+[0,0])])
    with mp.workdps(60+n):
        L=[[(-1)**k*math.factorial(k)*sum(mp.mpf(x)/(i+1)**(k+1) for i,x in enumerate(p))
            for p in polys] for k in range(4)]
    with mp.workdps(43):
        rows=[]
        for i in range(n):
            th=mp.pi*(i+mp.mpf('.5'))/n
            c=[mp.mpf(1)]+[2*mp.cos(th*j) for j in range(1,n)]
            row=[(1+mp.cos(th))/2]+[mp.fdot(l,c)/n for l in L]
            rows.append(' '.join(map(str,row)))
        return '\n'.join(rows)+'\n'
def compile():
    build.mkdir(exist_ok=True)
    serialize()
    subprocess.run(['g++','-O3','-std=gnu++17',str(ROOT/'src/si3series.cpp'),'-lquadmath','-o',str(binary)],check=True)
def spectrum(z,n):
    return subprocess.check_output([str(binary),str(input_table)],input=f'{z} {n}\n'+nodes(n),text=True).split()
def run(grid):
    start=time.time()
    compile()
    old=json.loads((ROOT/'results/si3spectrum.json').read_text())
    rows=[]
    for entry in old['rows']:
        z=entry['z']
        vals=[spectrum(z,n) for n in grid]
        with mp.workdps(36):
            diff=abs(mp.mpf(vals[-1][-1])-mp.mpf(entry['values'][-1]))
            print(z,*[x[-1] for x in vals],mp.nstr(diff,6),time.time()-start,flush=True)
            rows.append(dict(z=z,values=vals,abs_diff=str(diff)))
        out=dict(nodes=grid,order=['A','B','C','total'],rows=rows)
        (ROOT/'results/si3series.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [12,20,32])
