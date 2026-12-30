"""Generate quadrature input from the exact rational coefficient matrix.
Requires a C++ compiler & libquadmath for deterministic evaluation."""
from si3check import read,s,v,ROOT,x,y,z
import numpy as np
from scipy.special import roots_legendre
import json,subprocess,time,sys
build=ROOT/'build'
input_table=build/'si3terms.txt'
binary=build/'si3angle'
def serialize():
    M=read()
    den=[x,y,z,z-1,x*z-1,y*z-1,(x+y)**2-4*s]
    for i in range(9):
        M[i][4]+=(1-s)*(M[i][2]+M[i][3])/2
        for j in (1,2,3):M[i][j]*=v
    with input_table.open('w') as f:
        for row in M:
            for a in row:
                d=a.q
                deg=[]
                for g in den:
                    h=0
                    while True:
                        q,r=divmod(d,g.p)
                        if r!=0:break
                        h+=1;d=q
                    deg.append(h)
                assert d.is_constant()
                p=a.p/d.leading_coefficient()
                terms=list(p.terms())
                print(len(terms),*deg,file=f)
                for k,r in terms:
                    print(*k[:3],r.numerator,r.denominator,file=f)
def compile():
    build.mkdir(exist_ok=True)
    serialize()
    subprocess.run(['g++','-O3','-std=gnu++17',str(ROOT/'src/si3angle.cpp'),'-lquadmath','-o',str(binary)],check=True)
def points(z,pairs):
    inp=f'{z} {len(pairs)}\n'+''.join(f'{a} {b}\n' for a,b in pairs)
    return subprocess.check_output([str(binary),str(input_table)],input=inp,text=True).split()
def integral(z,n):
    y,w=roots_legendre(n)
    inp=f'{z} {-n}\n'+''.join(f'{(a+1)/2:.18g} {b/2:.18g}\n' for a,b in zip(y,w))
    return subprocess.check_output([str(binary),str(input_table)],input=inp,text=True).strip()
def run(grid):
    start=time.time()
    compile()
    old=json.loads((ROOT/'results/singlet_box_angles.json').read_text())['evaluations']
    rows=[]
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        a=old[str(float(z))]['stages'][-1]
        ref,se=a['mean'][2],a['se'][2]
        vals=[integral(z,n) for n in grid]
        print(z,*vals,ref,se,(float(vals[-1])-ref)/se,time.time()-start,flush=True)
        rows.append(dict(z=z,values=vals,reference=ref,reference_se=se,pull=(float(vals[-1])-ref)/se))
        out=dict(normalization='Born, coefficient of a^3 kappa, gg pair only in qqbar gg vector box',nodes=grid,rows=rows)
        (ROOT/'results/si3spectrum.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':run(list(map(int,sys.argv[1:])) or [20,32,48])
