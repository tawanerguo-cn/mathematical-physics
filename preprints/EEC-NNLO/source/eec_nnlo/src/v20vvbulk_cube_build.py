"""CSE for explicit normalized-alpha kernels; charts carry all Mellin powers."""
from v20vvbulk_cube import *
from math import lcm
import subprocess
def factor22(data):
    # Multiply each m=1 term by F to share one denominator and rank 2.
    h=defaultdict(Poly)
    for (c,m,a,p),v in homogenize(data,2).items():
        if m==0:h[c,0,a,p]+=v;continue
        assert m==1 and sum(a)==0
        for i,j,ix in ((0,1,0),(0,2,None),(1,2,5)):
            u=list(a);u[i]+=1;u[j]+=1
            e=list(p)
            if ix is not None:e[ix]+=1
            h[c,0,tuple(u),tuple(e)]+=v
    return {k:v for k,v in h.items()if v}
def num(x):
    return f'({int(x.p)}./{int(x.q)})' if x.q!=1 else str(int(x.p))+'.'
def polyemit(rows):
    cache={};lines=[]
    def push(s):
        if s not in cache:
            key=f'y{len(cache)}';lines.append(f'const W {key}={s};');cache[s]=key
        return cache[s]
    def tree(xs,op='*'):
        while len(xs)>1:
            xs=[push(xs[i]+op+xs[i+1]) if i+1<len(xs) else xs[i]for i in range(0,len(xs),2)]
        return xs[0] if xs else 'one'
    def mono(p):
        return tree([(f'e[{i}]'if t>0 else push(f'1./e[{i}]'))for i,t in enumerate(p)for _ in range(abs(t))])
    groups=defaultdict(list)
    sums=defaultdict(lambda:defaultdict(list))
    for p,out in sorted(rows.items()):
        first=next(q for k,q in sorted(out.items())if q)
        pattern=tuple((k,q/first)for k,q in sorted(out.items())if q)
        groups[pattern].append((first,mono(p)))
    for s,f in groups.items():
        g=Q(gcd(*(abs(int(c.p))for c,v in f)),lcm(*(int(c.q)for c,v in f)))
        y=tree([v if c==g else push(num(c/g)+'*'+v)for c,v in f],'+')
        for k,q in s:sums[k][q*g].append(y)
    for k,terms in sorted(sums.items()):
        y=tree([push(num(q)+'*'+tree(v,'+'))for q,v in terms.items()],'+')
        lines.append(f'out[{k}]={y};')
    return '\n'.join(lines)
def matrix22(data,bubble=False):
    basis=sorted(set(a for c,m,a,p in data))
    lines=[]
    for i,b in enumerate(basis):
        rows=defaultdict(dict)
        for (c,m,a,p),v in data.items():
            if a!=b:continue
            for j in range(5):
                if v[j]:rows[p][5*c+j]=v[j]
        lines.append(f'__attribute__((noinline)) void basis{i}(const W*e,W*out)'+'{\nconst W one=e[0]/e[0];\n'+polyemit(rows)+'\n}')
    lines.append('__attribute__((noinline)) void kernel(const W*e,const W*a,const W&f,W*out){ W v[10];')
    for i,b in enumerate(basis):
        factor='*'.join(f'a[{j}]'for j,d in enumerate(b)for _ in range(d))
        factor=factor or '(f/f)'
        lines.append('{\n'+f'const W q={factor}'+(''if bubble else '/f')+f';for(W &x:v)x=W{{}};basis{i}(e,v);for(int j=0;j<10;j++)out[j]+=q*v[j];'+'}')
    lines.append('}')
    return '\n'.join(lines)
def gen22():
    folder.mkdir(exist_ok=True,parents=True)
    k=(2,2); data=factor22(readcube(k))
    print('size',len(data),flush=True)
    kernels=matrix22(data)
    print('CSE',len(kernels),kernels.count('\n'),flush=True)
    (folder/'cube22.hpp').write_text(kernels,encoding='utf-8')
    with (folder/'cube22.txt').open('w',encoding='utf-8')as out:
        for (sec,chart,rev,ori,t),R,det,L,V in chartrows(k,data):
            d=np.maximum(0,1-L)
            assert set(d).issubset({0,1,3}) and V.max()<=15 and sum(d>0)<=3
            print(sec,chart,rev,det,*images(k)[ori],*t,*R.ravel(),*d,*V,file=out)
    old=(root/'src'/'v20four.cpp').read_text(encoding='utf-8')
    geo=old[old.index('struct Image'):old.index('inline void kernel')]
    (folder/'geometry.hpp').write_text(geo,encoding='utf-8')
def build():
    gen22()
    subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-Ibuild/v20vvbulk',
                    '-mstackrealign',
                    'src/v20vvbulk_cube.cpp','-o',str(folder/'cube22.exe')],cwd=root,check=True)
if __name__=='__main__':build()
