"""Single-collinear extensions minus the independent double-collinear overcount.
Not a physical all-RR pole sum. Does not resolve overlapping three-leg or soft strata."""
from v8dcangle import root,mp,json,stripped

def integrated(tree,gg,eta=1):
    # inputs are four-body epsilon^-2 through epsilon^2.
    c=mp.taylor(lambda e:mp.exp(mp.euler*e)*mp.gamma(1-e)/mp.gamma(2-2*e)*eta**(-e),0,4)
    def prod(a,b):return [sum(a[k]*b[j-k]for k in range(j+1))for j in range(5)]
    def plus(a,b,f=1):return [u+f*v for u,v in zip(a,b)]
    q=prod(c,[4,-5,1,0,0]);g=prod(c,[4,-mp.mpf(13)/3,mp.mpf(1)/9,mp.mpf(2)/27,mp.mpf(4)/81]);f=prod(c,[0,-mp.mpf(4)/3,mp.mpf(4)/9,mp.mpf(8)/27,mp.mpf(16)/81])
    u,v,w=tree
    x,y=gg
    return [prod(q,plus(plus(u,u),x,-1)),plus(prod(q,plus(plus(v,v),y,-1)),prod(g,x)),prod(g,y),plus(prod(f,x),prod(q,plus(w,w))),prod(f,y)]
def run():
    mp.dps=46
    def load(n):return {float(k):v for k,v in json.load(open(root/'results'/(n+'.json')))['points'].items()}
    match=load('v4b_match');uv=load('v4b_uv');double=load('v8dcangle');gg=load('v4b_gg')
    tab={};grid=load('v9cone_grid')
    for z,m in match.items():
        raw=uv[z]['tree4']
        assert z in grid and '22' in grid[z] and '16' in grid[z]
        B=[[mp.mpf(n)for n in g]+[mp.mpf(r[3])]for g,r in zip(m['tree4'],raw)]
        G=[[mp.mpf(n)for n in g]+[mp.mpf(r[3])]for g,r in zip(m['gg'],gg[z]['n28'])]
        def extra(n):
            x,y,d,r=(a[-1] for a in grid[z][str(n)])
            return ([u+[mp.mpf(v)]for u,v in zip(B,(x+r,y-r/2,d))],[u+[mp.mpf(v)]for u,v in zip(G,(x,y))])
        L=integrated(*extra(22))
        mid=integrated(*extra(16))
        direct=integrated([u+[e[-1]]for u,e in zip(uv[z]['direct_check_tree4'],extra(22)[0])],[u+[e[-1]]for u,e in zip(gg[z]['n28'],extra(22)[1])])
        P=[row[:]for row in L]
        for i,d in zip([0,1,3],double[z]['coeffs']):
            for j in range(5):P[i][j]-=mp.mpf(d[j])
        LO=stripped(mp.mpf(str(z)))
        assert max(abs(v[0]-k*LO)/(1+abs(LO))for v,k in zip(P,[4,4,4,0,0]))<mp.mpf('1e-11')
        scale=[max(float(abs(p-q)/(1+abs(p)))for p,q in zip(a,b))for a,b in zip(L,direct)]
        fmt=lambda d:[[mp.nstr(v,18) for v in row]for row in d]
        tab[str(z)]=dict(single=fmt(L),single_minus_independent=fmt(P),direct_input_change=scale,finite_mesh_shift=[float(a[-1]-b[-1])for a,b in zip(L,mid)])
        print(z,mp.nstr(LO,10),max(scale),flush=True)
    (root/'results/v9cone_integrated.json').write_text(json.dumps(dict(eta=1,colors=['FFF','FFA','FAA','FFf','FAf'],powers=[-4,-3,-2,-1,0],note='Only the stated mass-extension model. Four-body matching through finite and numerical direct epsilon^1 and epsilon^2. Finite columns are numerical. No simultaneous soft or triple-collinear subtraction.',points=tab),indent=1)+'\n')
if __name__=='__main__':run()
