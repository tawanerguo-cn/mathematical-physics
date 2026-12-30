"""One extra coefficient in the rapidity regulator on the A,C,D sectors."""
from v20backneg5_simple import *
from v20backneg_euler import expanded

@cache
def angular(i,j,rates,kind,slot,G,top):
    y=expanded(kind,slot,(i,j),rates,top)
    h=norm_series(G)
    return {d:[s.expand(sum(h[n-m]*y.get((d,m-1),s.S.Zero)for m in range(n+1)))for n in range(top+2)]for d in (-1,0,1)}

def collect(T):
    ans=defaultdict(lambda:s.S.Zero)
    st=monotonic()
    for (c,tag,i,j,rates,kind,slot,G),v in T.items():
        val=v.valuation();top=5-val
        if top< -1:continue
        assert top<=4
        w=angular(i,j,rates,kind,slot,G,top)
        for a,g in enumerate(v.coeffs()):
            if not g or a>6:continue
            s0=s.Rational(str(g))
            for d,V in w.items():
                for n,p in enumerate(V[:7-a]):
                    if p:ans[tag,c,n+a-6,-d]+=p*s0
    out={k:s.expand(v)for k,v in ans.items()if s.expand(v)}
    print('total',len(out),round(monotonic()-st,2),usage(),flush=True)
    return out
def check(u,part,out):
    name=results/f'v20backneg5_{u}{part}.json'
    data=json.loads(name.read_text('utf8'))
    base={(tag,i,n,j):s.sympify(v)for tag,i,n,j,v in data['parts']}
    dif={k:s.expand(out.get(k,0)-base.get(k,0))for k in set(out)|set(base)if k[3]>=0 and k[2]<0}
    assert not any(dif.values()),[k for k,v in dif.items()if v][:4]
def save_der(u,count,out,part='',deep=False):
    if not deep and not part:part='trial'
    d=dict(u=u,deep=deep,count=[[list(k),v]for k,v in count.items()],
           scope=('q^1 is h=-1. Deep source through degree six, all coefficients through b^0.'if deep else
                  'q^1 is h=-1. b^0 is provisional with the input p(b) truncated to degree four.'),
           parts=[[*k,str(v)]for k,v in sorted(out.items())])
    S=defaultdict(lambda:s.S.Zero)
    for (tag,c,j,a),v in out.items():S[c,j,a]+=v
    d['rows']=[[*k,str(s.expand(v))]for k,v in sorted(S.items())if s.expand(v)]
    f=results/f'v20backneg5_der{u}{part}.json'
    f.write_text(json.dumps(d,indent=1)+'\n',encoding='utf8')
    print('wrote',f.name,len(d['rows']),flush=True)
    return d
def compute_der(u):
    C,T=accumulate(u,prec=7)
    out=collect(T)
    stage=''if u==1 else 'simple'
    check(u,stage,out)
    save_der(u,C,out,stage)
if __name__=='__main__':
    install(840)
    for u in list(map(int,sys.argv[1:]))or [1,2]:compute_der(u)
