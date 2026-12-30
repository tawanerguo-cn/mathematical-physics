"""Build the finite CDR kernel and prove integer powers after resolution."""
from v20vvbulk import *
import subprocess
from functools import reduce
folder=root/'build'/'v20vvbulk'
exe=folder/'rv.exe'
def orientations(l=2):
    # Map the labelled loop mass onto every image. Its stabilizer is
    # included in series(), because the energy and angular domains are folded.
    out=[]
    for q in combinations(range(4),l):
        p=q+tuple(i for i in range(4)if i not in q)
        out.append(tuple(masks.index(perm(m,p))for m in masks))
    assert len(set(o[0 if l==2 else 6]for o in out))==len(out)
    return out

def series(data,l):
    v=defaultdict(lambda:defaultdict(Q))
    for (c,k,e),w in data.items():
        if sum(k)==l:
            for o in arrangements((1<<l)-1):
                ep=tuple(e[j]for j in o)
                for j,q in enumerate(w):
                    v[ep][colors.index(c),j]+=q/4
    return {e:{k:x for k,x in d.items()if x}for e,d in v.items()if any(d.values())}

def rules(data,triangle=False):
    info=[]
    ans=[]
    if triangle:
        from v20vvbulk_tri import triorient as mappings, triseries as expand
    else:
        mappings,expand=orientations,series
    tab={l:list(expand(data,l))for l in (2,3)}
    for (theta,outer),rev,chart in product(((0,0),(1,0),(1,1)),range(2),range(3)):
        if outer and chart==1:continue
        w,e,spin=powers4(theta,rev,outer,chart)
        J=np.array(([1,1,0],[1,-1,1],[-1,-1,1])[chart] if not outer else ([0,1,0] if chart==0 else [0,-1,1]))
        # phase volume exponents of Delta^b
        base=w[1:]
        H=np.array([np.min(e[list(mass(m))],0)for m in masks])
        for l in (2,3):
            for j,o in enumerate(mappings(l)):
                if not tab[l]:continue
                E=np.array(tab[l])
                h=H[list(o)]
                low=(E@h+w).min(0)
                d=np.maximum(0,-low[1:]-J)
                q=base+h[0 if l==2 else 6,1:]
                assert low[0]>=1
                assert sum(d>0)<=2 and d[0]<=1 and d[1]<=3 and d[2]<=1
                assert min(q)>=0 and max(q)<=15 and np.all(q[d>0]>0)
                params=[int(v)for v in (*q,*d)]
                if triangle:
                    qq=base+(h[6,1:] if l==2 else 0)
                    assert min(qq)>=0 and max(qq)<=15 and np.all(qq[d>0]>0)
                    params.extend(map(int,qq))
                ans.append((4 if outer else 2*theta,rev,chart,j,l-2,params))
                info.append(dict(theta=theta,outer=outer,rev=rev,chart=chart,permutation=j,
                                 loop=l,minima=low.tolist(),powers=params,size=len(E)))
    return ans,info

def generate(data,triangle=False):
    folder.mkdir(exist_ok=True,parents=True)
    rows,info=rules(data,triangle)
    if triangle:
        from v20vvbulk_tri import triorient as mappings, triseries as expand
    else:
        mappings,expand=orientations,series
    maps=mappings(2)+mappings(3)
    lines=['int perms[][10]={'+','.join('{'+','.join(map(str,o))+'}' for o in maps)+'};',
           'struct Rule{int ax,ay,ap,dx,dy,dp,bx,by,bp;}; Rule rr[5][2][3][12][2]{};','void setrules(){']
    for i,j,k,r,h,params in rows:
        lines.append(f'rr[{i}][{j}][{k}][{r}][{h}]='+'{'+','.join(map(str,params))+'};')
    lines.append('}')
    def num(q):
        return f'(T({int(q.p)})/{int(q.q)})' if q.q!=1 else str(int(q.p))
    for l in [2,3]:
        table=expand(data,l)
        lines.append(f'void kernel{l}(const Wide*x,WideResult& out)'+'{')
        expr={}
        terms=defaultdict(lambda:defaultdict(list))
        grouped=defaultdict(list)
        for i,(e,vals)in enumerate(table.items()):
            factors=[]
            for j,m in enumerate(e):
                factors.extend([f'x[{j}]' if m>0 else f'inv{j}']*abs(m))
            for j,m in enumerate(e):
                if m<0 and f'inv{j}' not in expr:expr[f'inv{j}']=f'1/x[{j}]'
            while len(factors)>1:
                old=factors
                factors=[]
                for j in range(0,len(old),2):
                    if j==len(old)-1:factors.append(old[j]);continue
                    item=old[j]+'*'+old[j+1]
                    key=next((s for s,t in expr.items()if t==item),None)
                    if key is None:
                        key='a'+str(len(expr));expr[key]=item
                    factors.append(key)
            first=vals[min(vals)]
            grouped[tuple((j,q/first)for j,q in sorted(vals.items()))].append((first,factors[0] if factors else '(x[0]/x[0])'))
        for pattern,addends in grouped.items():
            if len(addends)>1:
                from math import lcm,gcd
                g=Q(gcd(*(abs(int(c.p))for c,s in addends)),lcm(*(int(c.q)for c,s in addends)))
                key='a'+str(len(expr))
                expr[key]='+'.join(f'({num(c/g)})*{s}'for c,s in addends)
            else:
                g,key=addends[0]
            for (col,deg),q in pattern:
                c=q*g
                terms[col,deg][abs(c)].append(('+'if c>0 else '-')+key)
        for key,item in expr.items():lines.append(f'const Wide {key}={item};')
        for (col,deg),groups in sorted(terms.items()):
            text='+'.join(f'{num(q)}*('+''.join(v)+')'for q,v in groups.items())
            lines.append(f'out[{col}][{deg}]={text};')
        lines.append('}')
    (folder/('tri.hpp'if triangle else 'rv.hpp')).write_text('\n'.join(lines)+'\n',encoding='utf-8')
    old=(root/'src'/'v20four.cpp').read_text(encoding='utf-8')
    geo=old[old.index('struct Image'):old.index('inline void kernel')]
    (folder/'geometry.hpp').write_text(geo,encoding='utf-8')
    filename='v20vvbulk_tri_certificate.json'if triangle else 'v20vvbulk_certificate.json'
    (root/'results'/filename).write_text(json.dumps(dict(permutations=maps,charts=info)),encoding='utf-8')
    print('generated',len(lines),sum(len(v)for v in lines),flush=True)

def build(triangle=False):
    if triangle:
        from v20vvbulk_tri import readtri
        generate(readtri(),True)
    else:generate(read())
    subprocess.run(['g++','-std=c++17','-O2','-march=native','-fno-math-errno','-Ibuild/v20vvbulk',
                    *(['-DBULKTRI'] if triangle else []),
                    'src/v20vvbulk.cpp','-o',str(folder/'tri.exe' if triangle else exe)],cwd=root,check=True)

if __name__=='__main__':
    import sys
    build('--tri' in sys.argv)
