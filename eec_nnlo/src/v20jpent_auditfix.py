"""Independent diagnostic for one rational factor missing in the original pinch-2 map."""
from v20jpent_auditold import *
def corrected(c,E,gram=None):
    out={}
    for (j,p,r,y,d,f,q,g,nu,eta,A),v in legacy(c,E):
        if gram is not None and g!=gram:continue
        out[j,(*p[:4],p[4]-d),r,y,d,f,q,g,nu,eta,A]=v
    return out
def fixed(Es):
    out=defaultdict(dict)
    for j in (0,2,1):
        engine=Fast(j)
        kernel=moments2(j)
        for E in Es:
            for h in (1,0):
                r={k:v for k,v in corrected('FFF',E,h).items()if k[0]==j}
                if not r:continue
                with contextlib.redirect_stdout(io.StringIO()):
                    x=first(engine,weights(r,j))
                    y=grouped(1,engine,x,False)
                    z=grouped(2,engine,y,False)
                t=contract2({(k,g):v for (p,k,g),v in z.items()if v.length()},kernel)
                print('candidate',j,E,h,t[-4],t[-3],flush=True)
                out[E].setdefault(h,{})[j]=t
        engine.clear()
    return out
def evaluate():
    inp=json.loads((results/'v20jpent_auditi2.json').read_text())
    Es=[(3,11),(3,9,11),(3,10,11)]
    F=fixed(Es)
    table={}
    for E in Es:
        name='_'.join(map(str,E))
        tot=json.loads((results/('v20jpent_FFF_'+name+'_cut2all.json')).read_text())
        w=F[E]
        parts={h:{k:s.expand(sum(z[k]for z in w[h].values()))for k in range(-6,2)}for h in (0,1)}
        diff={j:{k:s.expand(s.sympify(inp[name].get(str(j),{}).get(str(k),'0'))-w[1].get(j,{}).get(k,0))for k in range(-6,2)}for j in range(3)}
        delta={k:s.expand(sum(z[k]for z in parts.values())-s.sympify(tot[str(k)]))for k in range(-6,2)}
        print(E,'change',delta[-4],delta[-3],'gram difference',[bool(any(t.values()))for t in diff.values()],flush=True)
        table[name]=dict(fixed=w,totals=parts,direct_minus_fixed_gram=diff,fixed_minus_old=delta)
    (results/'v20jpent_auditfix.json').write_text(json.dumps(table,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':evaluate()

