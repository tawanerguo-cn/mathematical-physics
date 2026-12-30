"""Reduction by a beta variable on the four-dimensional 12-gap families."""
from v20rfseven_guard import install,usage
if __name__=='__main__':install(885)
from v20backdual import *
import v20backgap12_gauss as gauss
from v20rvjet_acomp import compress
from v20rvjet_ibp import addterm
TAGS={'A1_A7_C1':'A1_A7','A1_A6_C1':'A1_A6','A1_C1_C7':'A1_C7','A3_C4_C7':'A3_C7'}

def array(k,name,fs,rows):
    h=gauss.H(fs)
    num,f,u,v,B=h.expand(rows)
    d=defaultdict(P)
    for col,p in num.items():
        for m,q in p.terms():
            i,j,x,y,n=map(int,m)
            if name in ('A1_C1_C7','A3_C4_C7'):x,y=y,x
            z=d[col,i+1-B[1],j+1-B[3],x,y]
            z[n]+=q
    return name,f,B,u,v,d
def group(k,want=tuple(TAGS)):
    fam=gauss.families(k)
    for name in want:
        fs=next((fs for fs in fam if gauss.tag(fs)==name),None)
        if fs:yield array(k,name,fs,fam[fs])
def average(tag):
    return (-1,2)if tag in ('A3_C1','A3_C7')else (1,1)
def shifted(v):
    if not v:return Series([],prec=6)
    r=v.val()+3
    assert r>=0,v
    if r>=6:return Series([],prec=6)
    i=next(i for i,x in enumerate(v.v.coeffs())if x)
    a=Series([0]*r+v.u.coeffs()[i+r-3:],prec=6)
    return a/Series(v.v.coeffs()[i:],prec=6)
@cache
def ybeta(y,u,v):
    return R(factorial(y-1))*poch(u+v-y,1)/poch(u+v,1)
def beta2(h,a,c,verbose=False):
    name,f,B,u,v,d=h
    tag=TAGS[name]
    mat=defaultdict(dict)
    dim=2 if tag=='A1_A7'else 1
    pre={};gg=set()
    for (col,i,j,x,y),p in d.items():
        D=list(B)
        if tag!='A3_C7':
            x+=y
            D[5]+=y
            if tag=='A1_C7':D[6]-=y
        m=Series(p.coeffs(),prec=6)
        for power,t,coef,G in terms(tag,a,c,D,u,v,i,j,x):
            if tag=='A3_C7':
                z=list(power);z[2]-=y;power=tuple(z)
                G=(G[0],(G[1][0]+y,*G[1][1:]))
            g=Gs(f,G)
            gg.add(tuple((r,s0,z)for n,r,s0,z in g))
            key=(G,y,id(coef))if tag=='A1_A7'else (G,y,0)
            if key not in pre:
                ratio=coef*ybeta(y,u,v)
                pre[key]=[shifted(t0*ratio)for t0 in rat(g)]
            for l,q in enumerate(pre[key]):
                if q.length():
                    addterm(mat[col],(power,t+dim*l,col),m*q)
    assert len(gg)==1
    raw={}
    for col,g in mat.items():
        if verbose:print('compress',col,len(g),usage(),flush=True)
        raw.update(compress(g,1))
    return {k:q for k,q in raw.items()if q.length()},smooth(gg.pop())

def contract(h,a=None,c=None,verbose=False):
    tag=TAGS[h[0]]
    if a is None:a,c=average(tag)
    st=time.monotonic()
    raw,g=beta2(h,a,c,verbose)
    print('weighted',len(raw),round(time.monotonic()-st,3),usage(),flush=True)
    M=Kernel(tag,a,c)
    try:z=M.integrate(raw,verbose)
    finally:M.clear()
    assert min((p.valuation()for p in z.values()if p.length()),default=9)>=1
    K=M.periods(g)
    out=defaultdict(Q)
    for (i,col),p in z.items():
        for n,r in enumerate(p.coeffs()[:6]):
            if not r:continue
            for l,w in enumerate(K[:6-n]):
                for j in range(12):
                    if w[i,j]:out[col,n+l-1,j]+=r*w[i,j]
    return {k:q for k,q in out.items()if q}
def write(k,tag,t):
    d=dict(k=k,tag=tag,colors=colors,orders=[-4,-3,-2,-1,0],totals=formula(t),
           rows=[[*key,str(q)]for key,q in sorted(t.items())])
    path=results/f'v20backdual_{k}_{tag}.json'
    path.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
def main(args):
    for k in (3,2):
        st=time.monotonic()
        for h in group(k,args or tuple(TAGS)):
            print('start',k,h[0],len(h[-1]),usage(),flush=True)
            t=contract(h,verbose=True)
            print('done',k,h[0],len(t),formula(t)['0'],round(time.monotonic()-st,2),usage(),flush=True)
            write(k,h[0],t)
if __name__=='__main__':main(sys.argv[1:])
