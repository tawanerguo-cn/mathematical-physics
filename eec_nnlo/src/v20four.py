"""Four-body angular insertion W, ordinary four-body cut B4, and the
regular difference g1 W - b^2 (O+col) for v19. All powers refer to b=-eps.
See derivations/v20four.md. Rebuild with --build after changing a header."""
from pathlib import Path
import argparse
import json
import subprocess
import numpy as np

root=Path(__file__).resolve().parents[1]
folder=root/'build'/'v20four'
exe=folder/'v20four.exe'
cmexe=folder/'v20four_moment.exe'
names=['FFF','FFA','FAA','FFf','FAf','S','G_F','G_A','D_q','E_0']

def singlet():
    # S numerator including all four orientations. Each pair permutation
    # occurs twice after the 1/4 projector. The -1/8 is applied in C++.
    from v11col import read,clear
    p,den=clear(read()['S'])
    assert den==(3,12,7,11,13,14)
    assert all((2*w).q==1 and m[-1]<=1 for m,w in p.terms())
    def horner(tab):
        if not tab:return '0'
        i=max(range(6),key=lambda i:sum(m[i]>0 for m in tab))
        if not any(m[i] for m in tab):return str(next(iter(tab.values())))
        a,b={},{}
        for m,w in tab.items():
            if m[i]:
                n=list(m);n[i]-=1;a[tuple(n)]=w
            else:b[m]=w
        return 'abcdef'[i]+'*('+horner(a)+')+('+horner(b)+')'
    nums=[horner({tuple(m[:-1]):int(2*w) for m,w in p.terms() if m[-1]==i}) for i in (0,1)]
    return ('inline void sing(T a,T b,T c,T d,T e,T f,T *out){\n'
            'T I=1/(2*a*f*(a+b+d)*(a+c+e)*(b+c+f)*(d+e+f));\n'
            f'out[0]=({nums[0]})*I;\n out[1]=({nums[1]})*I;\n}}\n')

def build():
    from v11weight import delta
    from v9cone_b import code
    folder.mkdir(exist_ok=True,parents=True)
    (folder/'kernels.hpp').write_text(code(3)+code(4)+delta()+singlet(),encoding='utf-8')
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Ibuild/v20four',
                    'src/v20four.cpp','-o','build/v20four/v20four.exe'],cwd=root,check=True)

def build_moment():
    if not (folder/'kernels.hpp').exists():build()
    subprocess.run(['g++','-std=c++17','-O3','-march=native','-fno-math-errno','-Ibuild/v20four',
                    'src/v20four_moment.cpp','-o','build/v20four/v20four_moment.exe'],cwd=root,check=True)

def moment(n=10,*,tiny=1.e-15,mapping=1,charts=32):
    if not cmexe.exists():build_moment()
    if charts not in (26,32):raise ValueError(charts)
    data=subprocess.check_output([str(cmexe),str(n),str(mapping),str(tiny),str(charts)],cwd=root)
    res=np.fromstring(data.decode('ascii'),sep=' ')
    if not np.all(np.isfinite(res)):raise ArithmeticError(res)
    return float(res[0]),res[1:].reshape(len(names),5)

def raw(x,n=None,*,tiny=1.e-15,mapping=None,az=None):
    """Rows given by names; columns b^-2 .. b^2, unmodified four-body cut."""
    if x=='C':return moment(n or 10,tiny=tiny,mapping=mapping or 1)[1]
    if not exe.exists():build()
    if az is None:az=-1 if float(x)>=.9 else (2 if float(x)>=.5 else 0)
    if not -1<=az<=5:raise ValueError(az)
    data=subprocess.check_output([str(exe),str(x),str(n or (20 if float(x)>=.9 else 16)),str(tiny),str(mapping or 2),str(az)],cwd=root)
    ans=np.fromstring(data.decode('ascii'),sep=' ').reshape((len(names),5))
    if not np.all(np.isfinite(ans)):raise ArithmeticError((x,n,ans))
    return ans

def combine(B,O,col):
    """b^4 times the contribution still missing from v19eval, rows 0..5.
    Columns b^0..b^4 here correspond to b^-4..b^0 of the RR.
    Keep numerical pole residuals for diagnostics."""
    from mpmath import mp
    g=[1,0,float(mp.zeta(2)/2),float(-mp.zeta(3)/3),float(9*mp.zeta(4)/16)]
    a=np.array([np.convolve(t,g)[:5] for t in B[:6]])
    a[:5]-=np.asarray(O,float)+np.asarray(col,float)
    return a

def three(x):
    if x=='C':
        def load(tag):
            return json.loads((root/f'results/v19{tag}.json').read_text(encoding='utf-8'))['points']['C']
        a=load('insert')
        return [np.array(q,float) for q in (a['D'],a['O'],load('col')['values'],np.pad(np.array(load('extend')['values'],float),((0,0),(2,0))))]
    from v19insert import val,projection,mp
    from v19col import col
    from v19extend import val2
    with mp.workdps(42):
        n=28
        ans=[]
        for j in range(n//2+1):
            b=mp.mpf('.024')*mp.expjpi(mp.mpf(2*j)/n)
            m=projection(mp.mpf(x),-b)
            d,o=val(b,m)
            ans.append((b,[d,o,col(b,m),[b*b*t for t in val2(b,m)]]))
        return np.array([[[float(mp.fsum((1 if j in (0,n//2) else 2)*(a[t][c]/b**k).real
                for j,(b,a) in enumerate(ans))/n) for k in range(5)] for c in range(5)] for t in range(4)])

def evaluate(x,n=None):
    """Return R4 rows 0..5, columns b^0..b^2. Valid at any 0<x<1."""
    _,o,c,_=three(x)
    return combine(raw(x,n),o,c)[:,2:]

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build',action='store_true')
    parser.add_argument('--order',type=int)
    parser.add_argument('--mapping',type=int)
    parser.add_argument('--raw',action='store_true')
    parser.add_argument('points',nargs='*')
    args=parser.parse_args()
    if args.build:build();build_moment()
    for x in args.points:
        b=raw(x,args.order,mapping=args.mapping)
        if args.raw:print(x,names,'b^-2 ... b^2\n',b,flush=True)
        else:
            d,o,c,j=three(x)
            print(x,names[:6],'b^-4 ... b^0, regular insertion after outer b^-2\n',combine(b,o,c),flush=True)
