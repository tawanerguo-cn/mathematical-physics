"""Last connected FFf term of the box and pentagon families."""
from v20vvbulk_atlas import *
from v20vvbulk_cube_build import *
kind=(1,1,2)
def source():
    groups=defaultdict(lambda:defaultdict(lambda:defaultdict(Q)))
    ids=[]
    for i,(c,e,M,tt) in enumerate(load(files['RVq'])['rows']):
        if c!='FFf' or sorted((s^t).bit_count()for s,t in zip(M,M[1:]))!=list(kind):continue
        ids.append(i)
        tab=groups[c,tuple(e),tuple(M)]
        for t in tt:
            w,d,s,E=unpack(t)
            tab[E][(*s,d)]+=w
    return ids,convert(groups,kind)
def homogeneous3(data,order=3):
    out=defaultdict(Poly)
    for (c,m,a,p),v in homogenize(data,order).items():
        if not m:out[c,m,a,p]+=v;continue
        assert m==1
        for i,j,ix in ((0,2,0),(1,3,9),(0,3,None),(2,3,5)):
            t=list(a);t[i]+=1;t[j]+=1
            q=list(p)
            if ix is not None:q[ix]+=1
            if ix==9:
                for o in (3,4,5):
                    r=list(p);r[o]+=1
                    out[c,0,tuple(t),tuple(r)]+=v
            else:out[c,0,tuple(t),tuple(q)]+=v
    return {k:v for k,v in out.items()if v}
def boxemit(data):
    rows=defaultdict(dict)
    for (c,m,a,p),v in data.items():
        assert m==0 and not v[0]
        for j in range(4):
            if v[j+1]:rows[(*p,*a)][j]=v[j+1]
    return '__attribute__((noinline)) void boxkernel(const W*e,W*out){\nconst W one=e[0]/e[0];\n'+polyemit(rows)+'\n}'
def buildbox():
    data=readcube(kind)
    text=(root/'src/v20vvbulk_cube.cpp').read_text(encoding='utf-8').split('struct Row{')[0]
    text=text[:text.index('#ifdef CUBEBUBBLE')]+text[text.index('Jet mul('):]
    (folder/'box112.hpp').write_text(text+boxemit(data)+'\n',encoding='utf-8')
    if not (folder/'geometry.hpp').exists():gen22()
    with (folder/'box112.txt').open('w',encoding='utf-8')as out:
        for (sec,chart,rev,ori,t),R,det,L,V in chartrows(kind,data,fan=tight):
            d=np.maximum(0,1-L)
            assert set(d).issubset({0,1,3})and V.max()<=15 and sum(d>0)<=3
            print(sec,chart,rev,det,*images(kind)[ori],*t,*R.ravel(),*d,*V,file=out)
    subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-mstackrealign',
                    '-Isrc','-Ibuild/v20vvbulk','src/v20vvbulk_box.cpp','-o',str(folder/'box112.exe')],cwd=root,check=True)
if __name__=='__main__':
    ids,data=source()
    x=homogeneous3(data)
    print(ids,len(data),len(x))
    print('d',Counter((m,a)for c,m,a,p in x))
    print('p',np.array([p for c,m,a,p in x]).min(0),len(set(p for c,m,a,p in x)))
    print('D',Counter(v.degree() for v in x.values()))
    save(kind,ids,x)
    buildbox()
