"""C four-parton hard kernels versus bare CDR plus integrated single-unresolved terms."""
from v5c_probe import ROOT,WORK,build,run,mp,json
from v4q_ibp import F,D,Reduction,load
from v4q_finite import rat,Evaluation,saved,decode
from v4q_poles import bq
from v4b_tree import at,relabel
from v4q_ibp import point,poles
from v4q_finite import vectors

I=(0,1,2,3)
C=(1,0,3,2)
V=(2,3,0,1)
CV=(3,2,1,0)
X=(0,3,2,1)
def A0(s,h):
    L=mp.log(rat(s))
    h0,h1,h2=[rat(h[i]) for i in range(3)]
    return h2+(mp.mpf('1.5')-L)*h1+(mp.mpf(19)/4-7*mp.pi**2/12-3*L/2+L**2/2)*h0
def calc(S,channel,table=None):
    r=Reduction(S)
    if table is None:
        obj=load(channel+'_kernel')
        obj['rows']=[row for row in obj['rows'] if row[0]=='FFF']
        table=r.reduce(obj)['FFF']
    loop=Evaluation(r).finite(table)
    if channel=='g':
        h=at(S,D)[0]
        ct=2*A0(S[0],h)
    else:
        h=bq(r)[1]
        assert h==(at(S,D)[-1]+at(relabel(S,C),D)[-1])/2
        ct=sum(2*w*A0(s,h) for w,s in zip((1,-1,1,1,-1,1),S))
    return (loop+ct)/8,loop/8,ct/8

def verify():
    mp.dps=60
    prog=build()
    qs=saved('q')
    gs=saved('g')
    checks=[tuple(map(F,row['S'])) for row in qs]+[
        point((3,5,4,6,9,4)),point((8,3,5,7,6,9)),point((13,11,17,19,23,8))]
    obj=load('q_kernel')
    obj['rows']=[row for row in obj['rows'] if row[0] in ('FFF','FFA')]
    out=[]
    for j,S in enumerate(checks):
        vectors(S)
        r=Reduction(S)
        table=r.reduce(obj)
        c,loop,cint=calc(S,'q',table['FFF'])
        x=bq(r)[1]
        ev=Evaluation(r)
        bbare=-sum(ev.finite(table[k]) for k in ('FFF','FFA'))/4
        b=bbare+11*rat(x[1])/12-(A0(S[1],x)+A0(S[4],x))/4
        rows=run(prog,[tuple(map(rat,relabel(S,o))) for o in [I,C]])
        v=(rows[0]+rows[1])/2
        def compare(target,source):
            assert abs(target-source)<mp.mpf('1e-26')*(1+abs(target))
            return dict(cdr=mp.nstr(target,35),antenna=mp.nstr(source,35),
                        scaled_error=float(abs(target-source)/(1+abs(target))))
        rec={'S':list(map(str,S)),'qC':compare(c,v[11]),'qB':compare(b,v[12]),
             'qC_original':float(v[4]),'qC_relabel_only':float(v[2]),'qB_relabel_only':float(v[9]),
             'qC_inferred_scale':float(1+(c-v[2])*8/v[8]),'qB_inferred_scale':float(1+(b-v[9])*8/v[10])}
        if j<len(gs):
            assert gs[j]['S']==qs[j]['S']
            g=calc(S,'g',decode(gs[j]['basis']['FFF']))[0]
            rec['gC']=compare(g,v[0])
        print(j,'qC',float(c),'qB',float(b),'qC source',float(v[4]),flush=True)
        out.append(rec)
    return out

if __name__=='__main__':
    out=verify()
    (ROOT/'results/v5c4.json').write_text(json.dumps(out,indent=2)+"\n")
