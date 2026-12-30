"""Close the finite-part constraints on H4+H5 using v20closed and exact Dalitz moments."""
from v20cmjoin import res,read,weights,cols,ctx,arb,sp,json
from v20rglobal import element
from v20rjoin import exact
def eval_zeta(f):
    v=sp.sympify(f)
    if v.free_symbols:raise ValueError(v.free_symbols)
    return element(v)
def build():
    D={};H={}
    for name in ('closed','hardff_moments','hard_moments','h3fp'):
        D[name],H[name]=read(name)
    a=D['closed'];b=D['hardff_moments']['H45'];p=D['hard_moments'];q=D['h3fp']
    assert q['columns']==p['columns']==cols
    output={};nc=0
    with ctx.workdps(85):
        for moment in ('M0','M1'):
            rows={};k=int(moment[-1])
            val=[]
            for i,c in enumerate(cols):
                d=a['colors'][c]['distribution']
                X=exact(a['colors'][c]['W'])
                W=sp.Symbol('W_'+c)
                old=b[moment][c]
                def replace(s):
                    u=exact(s).subs(W,X)
                    assert not u.free_symbols
                    return sp.expand(u)
                total=exact(d['total'])/2
                fp=sp.expand(total-exact(d['v'+str(k)]))
                assert fp==replace(old['physical_open_fp'])
                # Evaluate the two plus distributions independently against z,1-z.
                def zs(arr):
                    return sum((-1)**j*sp.factorial(j)*exact(t)for j,t in enumerate(arr))
                sm,ba=map(zs,(d['small'],d['back']))
                x0,x1=map(exact,(d['mu0'],d['mu1']))
                assert not sp.expand(fp-(x0-x1-sm+ba if k==0 else x1+sm-ba))
                h3=exact(q['expression'][moment][c])
                rest=sp.expand(fp-h3)
                assert rest==exact(q['required_H45'][moment][c])
                if old['H45_exact'] is not None:assert rest==replace(old['H45_exact'])
                ball=arb(old['H45_constant'])+eval_zeta(replace(old['H45_additive_unknown']))
                assert ball.overlaps(eval_zeta(rest))
                assert arb(p['moments'][moment]['vector'][i]).overlaps(eval_zeta(h3))
                val.append((fp,h3,rest))
                nc+=1
            val.append(tuple(sp.expand(sum(w*v for w,v in zip(weights,U)))for U in zip(*val)))
            for c,U in zip(cols+['nf5'],val):
                rows[c]={a:str(t)for a,t in zip(('open','H3','H45'),U)}
                rows[c]['numeric']=[str(sp.N(t,32))for t in U]
            output[moment]=rows
    return dict(scope='Born dz, a^3, FP on the ordinary open interval, M0 tests (1-z) and M1 z. Contacts excluded. H45 is inferred by conservation, not directly integrated.',
              checks=nc,sha256=H,weights=list(map(str,weights)),moments=output)
if __name__=='__main__':
    r=build()
    for k,u in r['moments'].items():print(k,u['nf5']['numeric'])
    (res/'v20hmomjoin.json').write_text(json.dumps(r,indent=1)+'\n',encoding='utf8')
