"""Certified exact D reconstruction of J=1, finite simplex expansion L.
The numerator degree follows from power counting; holdouts are separate.
"""
from v4loop import *
from cdr_project5 import interpolate,Poly,enc,dec
from math import ceil
def collapse(obj,L):
    scale=F(*obj.get('multiplier',[1,1]))
    tab=defaultdict(lambda:defaultdict(F))
    R=M=0
    for col,ext,masks,terms in obj['rows']:
        n=len(masks)
        for t in terms:
            q,d,e,E=unpack(t)
            assert 2*E[0]+sum(E[1:])<=n
            tab[tuple(masks),col,E,d][e]+=q
            R=max(R,d+n-2+L)
            M=max(M,sum(e)+sum(E)+L-1)
    b=defaultdict(list)
    for (masks,col,E,d),r in tab.items():
        p=C.from_dict(dict(r))*scale
        if p:b[masks].append((col,E,d,p))
    return R,M,b
def project_rows(c,h,L):
    D=2+2*h
    v=defaultdict(lambda:zero)
    for masks,rows in c.items():
        s=Sector(masks,D,L)
        if not s.Fp:continue
        for col,E,d,p in rows:
            v[col]+=p*D**d*s.moment(E)
    op=Projection(D,4)
    return {k:op.sum(fold(p)) for k,p in v.items()}
def den(h,M):
    return h*prod(2*h+1+2*i for i in range(M//2))*prod(5*h+2+i for i in range(2*M))
def compute(file,label,L):
    t=time.time()
    src=ROOT/'results'/file
    sha=hashlib.sha256(src.read_bytes()).hexdigest()
    R,M,c=collapse(load(file),L)
    print('bounds',R,M,len(c),time.time()-t,flush=True)
    H=Poly([0,1]);d=den(H,M)
    deg=R+d.degree()-1
    grid=list(map(F,range(1,deg+2)))
    tests=[F(7,9),F(13,8),F(25,2)]
    tab=[]
    for h in grid+tests:
        tab.append(project_rows(c,h,L))
        print(h,list(map(len,tab[-1].values())),time.time()-t,flush=True)
    data=dict(file=file,sha=sha,J=1,L=L,power_bound=R,mass_bound=M,degree_bound=deg,denominator=enc(d),
        grid=list(map(str,grid)),holdouts=list(map(str,tests)),rows={})
    for col in colors:
        if col not in tab[-1]:continue
        val=[a[col] for a in tab]
        out=[]
        for key in sorted(set().union(*val)):
            y=[row.get(key,F(0))*d(h) for row,h in zip(val,grid+tests)]
            p=interpolate(grid,y[:len(grid)])
            assert all(p(h)==v for h,v in zip(grid+tests,y))
            if p:out.append([*key,enc(p)])
        data['rows'][col]=out
        print(col,len(out),max(len(x[-1])-1 for x in out),flush=True)
    (ROOT/'results'/('v4interp_'+label+'.json')).write_text(json.dumps(data,separators=(',',':'))+'\n')
def at(data,col,h):
    d=dec(data['denominator'])(h)
    return {(e,i,j):v/d for e,i,j,a in data['rows'][col] if (v:=dec(a)(h))}
if __name__=='__main__':
    lab=sys.argv[1];L=int(sys.argv[2])
    compute('v4'+('test_box' if lab=='s' else lab)+'_kernel.json.gz',lab+str(L),L)
