"""Additional labelled PP and PS projections reusing the same Gauss family as PG."""
from mi3_trace import *
from mi3_project import collect
from mi3_reduce import ZERO,ang,add,scale,serial,mul,Q,weights,getpole
from mi3_eval import mp,exact,poles
import mi3_eval

# code ordering i,k,l,h,j. Keys give original labels in this ordering.
sets={'R':'15','m':'234','s':'34','Q':'2345','k':'25','l':'35','h':'45','t':'345'}
cases={
 'PPa':('15342',('A3','B3','T1','T2','T3')),
 'PPb':('14352',('SL',)),
 'PPc':('13452',('SR',)),
 'PSa':('12453',('SL','SR','T1','T2','T3')),
 'PSb':('14253',('B3',)),
 'PSc':('15243',('A3',))}
def newden(order,tag):
    reverse={frozenset(k):v for v,k in sets.items()}
    def idx(j):return str(order.index(j)+1)
    return ''.join(reverse[frozenset(map(idx,sets[h]))] for h in DIA[tag][-1])
def project(case,rows):
    order,names=cases[case]
    idx=[order.index(i) for i in '12345']
    perm=[PAIRS.index(tuple(sorted([idx[i],idx[j]]))) for i,j in PAIRS]
    den={key:newden(order,key) for key in names}
    out={}
    for a,b in combinations_with_replacement(names,2):
        key=a+'_'+b
        transformed=[(p,sorted(perm[j] for j in v),n) for p,v,n in rows[key]]
        out[key]=collect(transformed,den[a]+den[b])
    return den,out
def run():
    counts=Counter()
    groups={s+k:defaultdict(lambda:ZERO) for s in ('PP','PS') for k in ('_P','_S','_CA')}
    info={};pairs={};rows=load()
    for case in cases:
        den,tab=project(case,rows)
        info[case]=dict(order=cases[case][0],den=den,lengths={k:len(v) for k,v in tab.items()})
        print(case,den,len(tab),sum(map(len,tab.values())),flush=True)
        for name,terms in tab.items():
            coef=defaultdict(lambda:ZERO)
            for v,n in terms:
                rank,cos,power,z,oz,x,y=v[:7]
                counts['projected']+=1
                u,h=ang(rank,cos,power,*v[7:])
                for i,c in enumerate([u,h]):
                    if c[0]:
                        k=(z,oz,x,y,i)
                        coef[k]=add(coef[k],scale(c,n))
            pairs[case+'_'+name]=serial(coef)
            for suffix,weight in zip(('_P','_S','_CA'),weights(name)):
                g=groups[case[:2]+suffix]
                if weight:
                    for k,c in coef.items():g[k]=add(g[k],scale(c,weight))
    agg={name:serial({k:mul(c,(Q([1]),Q([4]))) for k,c in g.items()}) for name,g in groups.items()}
    print('degrees',sorted(set(tuple(v[2:4]) for data in pairs.values() for v,p,q in data)))
    print('totals',len(pairs),counts['projected'],sum(map(len,pairs.values())),sum(map(len,agg.values())))
    print('sums',[(k,getpole(v),sum(t[-1] for t,p,q in v)) for k,v in agg.items() if v])
    return dict(indices='see mi3_reduced',cases=info,pairs=pairs,groups=agg)
RED=ROOT/'results/mi3_extra.json'
def evaluate(data):
    mp.mp.dps=45
    out={}
    for z in (ROOT/'data/nine_z.txt').read_text().split():
        x=poles(z,table=data);y=poles(z,taildigits=22,dps=37,table=data)
        errs={k:mp.nstr(max(abs(a-b) for a,b in zip(x[k],y[k])),6) for k in x}
        out[z]=dict(terms={k:[mp.nstr(a,25) for a in row] for k,row in x.items()},max_abs_change=errs)
        print(z,{k:float(row[-1]) for k,row in x.items()},errs,flush=True)
    return out
if __name__=='__main__':
    data=run()
    RED.write_text(json.dumps(data,indent=1)+'\n')
    val=evaluate(data)
    (ROOT/'results/mi3_extra_values.json').write_text(json.dumps(val,indent=2)+'\n')
