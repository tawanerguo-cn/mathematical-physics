"""Diagnostic comparison of the old conditional chart and unprojected i2 numerator."""
from v20jpent_cross import *
from v20jpent_rw import contract2
def legacy(c,E):
    for (j,p,r,y,d,f,q,g,nu,eta,A),v in records(c,E).items():
        yield (j,(*p[:4],p[4]+d),r,y,d,f,q,g,nu,eta,A),v
def oldg(Es):
    out={}
    for j in (0,1,2):
        engine=Fast(j)
        kernel=moments2(j)
        for E in Es:
            r={k:v for k,v in legacy('FFF',E)if k[7]==1 and k[0]==j}
            if not r:continue
            with contextlib.redirect_stdout(io.StringIO()):
                x=first(engine,weights(r,j))
                y=grouped(1,engine,x,False)
                z=grouped(2,engine,y,False)
            t=contract2({(k,g):v for (p,k,g),v in z.items()if v.length()},kernel)
            print('conditional',j,E,t[-4],t[-3],flush=True)
            out.setdefault(E,{})[j]=t
        engine.clear()
    return out
def run():
    inp=json.loads((results/'v20jpent_auditi2.json').read_text())
    Es=[tuple(map(int,k.split('_')))for k in inp]
    old=oldg(Es)
    table={}
    for E in Es:
        tag0='_'.join(map(str,E))
        tot=json.loads((results/('v20jpent_FFF_'+tag0+'_cut2all.json')).read_text())
        w=old[E]
        ng={k:s.expand(s.sympify(tot[str(k)])-sum(z[k]for z in w.values()))for k in range(-6,2)}
        diff={j:{k:s.expand(s.sympify(inp[tag0].get(str(j),{}).get(str(k),'0'))-w.get(j,{}).get(k,0))for k in range(-6,2)}for j in range(3)}
        print(E,ng[-4],[z[-4]for z in diff.values()],[z[-3]for z in diff.values()],flush=True)
        table[tag0]=dict(old_gram=w,old_non_gram=ng,direct_minus_conditional_gram=diff)
    (results/'v20jpent_auditold.json').write_text(json.dumps(table,indent=1,default=str)+'\n',encoding='utf8')
if __name__=='__main__':run()

