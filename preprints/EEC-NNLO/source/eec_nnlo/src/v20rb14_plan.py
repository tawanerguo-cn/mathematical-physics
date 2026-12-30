"""Compact integer recurrence plan for all shifts. Two extra integer samples validate interpolation."""
from v20rb14_exact import *
from v20rb14_run import archive
from pathlib import Path
import subprocess,json,os

build=root/'build/v20rb14'
build.mkdir(parents=True,exist_ok=True)
def emit(T,label,verbose=True):
    plan,groups,suffix=group_rows(T,verbose)
    p1,s1,d1,den,off,lbase=suffix
    lo,paths,f0,M=plan
    k0,p0,n0,a0,b0,d0=lo
    l0=a0+b0;ll=f0[3];tt=f0[4]
    ts=min(k+p-n for k,p,n,a,b,d in set(paths)|{lo})
    Y=system_mat(lo,f0)
    lines=[];aux=[];terms=[];sites=[];bounds=[];depth=[]
    names=sorted({k for row in groups.values()for k,v in row.items()if v})
    neg=-1000
    def factors(args):
        return [q for v in args for q in v]
    def node(src,sg,z,cells=()):
        z=ONE*z
        j=len(lines)
        line=[src,sg,*[int(z.to_dict().get((i,k),0))for k in range(2)for i in range(2)],len(cells)]
        vals=[neg]*9
        if src<0:
            vals[3 if j==0 else 6]=0
            size=0
        else:
            Y0=bounds[src]
            size=depth[src]+1
            for o in range(9):
                vals[o]=Y0[o]+1 if z else Y0[o]
                if sg:
                    vals[o]=max(vals[o],*(Y0[i]+int(Y[i][o].degrees()[0]) for i in range(9)if Y[i][o]))
        for key,deg,a,b,v in cells:
            assert deg>=0
            line.extend([key,deg,a,b,*factors(v)])
            size=max(size,depth[key]+deg+int(bool(b)))
            for i,w in enumerate(bounds[key]):vals[i]=max(vals[i],w+sum(n for s,k,n in v))
        lines.append(' '.join(map(str,line)))
        depth.append(size)
        bounds.append(vals)
        return j
    node(-1,0,0);node(-1,0,0)
    @cache
    def face(p,n,a,l,T):
        if (p,n,a,l,T)==f0:return 1
        if p>p0:src=(p-1,n,a,l,T);r=2*hh+p;sg=1
        elif n>1:src=(p,n-1,a,l,T);r=n-1;sg=1
        elif T<tt:src=(p,n,a,l,T+1);r=4*hh+2+T;sg=1
        elif l<ll:src=(p,n,a,l+1,T);r=2*hh+l;sg=-1
        else:src=(p,n,a-1,l,T);r=hh+a-1;sg=-1
        return node(face(*src),sg,r)
    def phi(q,a,b,down=0):
        k,p,n,u,v,d=q
        f=[(2,1+k0,k-k0),(3,d0,d-d0-down),(1,b0,v-b0),(2,l0,u+v-l0),(4,2+ts,k+p-n-ts)]
        assert all(z>=0 for a0,b0,z in f)
        return face(p,n,u,u+v,k+p),d-d0,a,b,f
    @cache
    def step(q):
        if q==lo:return 0
        mode,src=paths[q]
        K,P,n,A,D,d=pars(src)
        i=step(src)
        m=n+src[5]-d0
        U=-L*d-m*X
        V=(m-d)*X
        if mode=='n':return node(i,0,L*(n-d),[phi(src,0,1)])
        if mode=='d':return node(i,-1,U,[phi(src,0,1),phi(q,1,0,1)])
        if mode=='k':return node(i,-1,K+U,[phi(src,0,1)])
        if mode=='p':return node(i,1,P-n-U,[phi(src,0,-1)])
        if mode=='a':return node(i,-1,A-V,[phi(src,-1,1)])
        assert mode=='b'
        return node(i,1,D+V,[phi(src,1,-1)])
    deg=0;height=0
    for q in sorted(groups,key=lambda r:(r[4],r[3],r[0]-r[5],r[1]-r[2]+r[5],r[5],r[2])):
        j=step(q)
        k,p,n,a,b,d=q
        f=[(2,1+p,p1-p),(2,a+b,s1-a-b),(3,d,d1-d)]
        for key,v in groups[q].items():
            if not v:continue
            deg=max(deg,max(bounds[j])+sum(t for _,_,t in f)+int(v.degrees()[0]))
            height=max(height,depth[j]+int(v.degrees()[1]))
            terms.append(' '.join(map(str,[j,names.index(key),*factors(f),len(v),*[m for (p0_,l0_),c in v.terms()for m in (int(p0_),int(l0_),int(c))]])))
    spec=(lo,f0,ts,*suffix)
    mat=[(i,j,p,t,int(c))for i,r in enumerate(Y)for j,v in enumerate(r)for (p,t),c in v.terms()]
    file=build/f'{label}.in'
    with file.open('w',encoding='ascii')as f:
        print(len(lines),len(terms),len(names),deg,height,len(mat),file=f)
        for r in mat:print(*r,file=f)
        f.write('\n'.join(lines+terms)+'\n')
    (build/f'{label}.cfg').write_text(json.dumps([spec,names]),encoding='utf8')
    print('recurrences, weights, rows, degrees',len(lines),len(terms),len(names),deg,height,flush=True)

def recover(label):
    spec,names=json.loads((build/f'{label}.cfg').read_text(encoding='utf8'))
    for i in (0,1):spec[i]=tuple(spec[i])
    rows=defaultdict(lambda:[{}for _ in range(9)])
    with (build/f'{label}.out').open(encoding='ascii')as src:
        for line in src:
            a,j,l,*w=map(int,line.split())
            rows[tuple(names[a])][j].update({(p,l):v for p,v in enumerate(w)if v})
    return tuple(spec),{k:[ring.from_dict(t)for t in q]for k,q in rows.items()}

def integer(T,label,validate=False,plan_only=False):
    emit(T,label)
    cmd=[build/'rec.exe',build/f'{label}.in',build/f'{label}.out']
    if plan_only:subprocess.run([*cmd,'probe'],check=True);return
    subprocess.run(cmd,check=True)
    full=recover(label)
    if validate:
        ref=exact(T)
        assert ref==full
        print('all integer coefficients agree with direct bivariate polynomial arithmetic',flush=True)
    archive(T,label,lambda t,z:full)

if __name__=='__main__':
    import sys
    label=sys.argv[1]
    ids=tuple(int(x)for x in sys.argv[2:]if x.isdigit())
    integer(data(ids),label,'--check' in sys.argv,'--probe' in sys.argv)
