"""Optional checked-integer contraction. Pure Python is v20rpair.rows(n)."""
from v20rpair_schur import *
from v20rvjet_rat import R
from v20input import ROOT
import struct,subprocess,json,gzip
build=ROOT/'build'
exe=build/'v20rpair_shift.exe'
def padded(x):
    assert all(int(q.q)==1 for q in x.coeffs())
    q=list(map(int,x.coeffs()))
    assert len(q)<=8
    return q+[0]*(8-len(q))
def setup(n,direct=False):
    assert n<=4
    sfx='_direct' if direct else ''
    text=build/f'v20rpair_{n}{sfx}.txt'
    bas=factorial(n-1)
    T=inputs(n)
    options=[(w,*key,*padded(t*bas))for w in range(n)for key,t in (expansion(w) if direct else expansion2(n,w)).items()]
    with text.open('w',encoding='ascii')as f:
        print(-n if direct else n,len(options),file=f)
        for w,i,l,j,t,p,*q in options:print(w,i,l,j,t,*p,*q,file=f)
        for (E,m,c,w),value in sorted(T.items()):
            for mt,sh,k,u0 in shifted(w,E,m,False):
                z=padded(value*(u0*32*bas))
                print(c,*E,*([0]*(6-len(E))),*mt,*sh,k,*z,file=f)
    return text
def compute(n,c,text):
    start=time.time()
    out=build/f'v20rpair_{n}_{c}.bin'
    subprocess.run([exe,text,str(c),out],check=True)
    print('compiled',n,c,time.time()-start,flush=True)
    return out
def combine_rows(n,c,out):
    t0=time.time()
    code=struct.Struct('<30b8q')
    scale=Q(1,32*factorial(n-1)**2)
    data=defaultdict(dict)
    with out.open('rb')as f:
        while chunk:=f.read(code.size*2048):
            for row in code.iter_unpack(chunk):
                sev=bool(row[10])
                g=row[:7]+(row[7:8 if sev else 10],)
                ex=(0,)+row[11:(30 if sev else 26)]
                plus(data[c,sev],ex,rational(g)*R(Poly(list(row[30:]))*scale))
    V={i:{k:x for k,x in M.items()if x}for i,M in data.items()}
    for key,T in V.items():print(key,len(T),min((x.val()for x in T.values()),default=None),round(time.time()-t0,1),flush=True)
    return V
def write(n,T):
    out=[]
    for (c,sev),W in sorted(T.items()):
        out.extend([c,sev,m,list(map(str,x.u.coeffs())),list(map(str,x.v.coeffs()))] for m,x in sorted(W.items()))
    path=results/f'v20rpair_{n}_schur.json.gz'
    path.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0))
def run(n,colors=(0,1,2,3,4,6)):
    text=setup(n)
    T={}
    for c in colors:T.update(combine_rows(n,c,compute(n,c,text)))
    write(n,T)
    return T
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
