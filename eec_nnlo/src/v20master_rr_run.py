"""Bounded two-circle extraction of inclusive 1+4 moments before expansion."""
from collections import defaultdict
from v20master_rr import read,kind,collect,evaluate,root,C,R,ctx,colors
import json,time

def circle(table,n,r,N):
    out=defaultdict(lambda:[[R(0)]*7 for _ in range(2)])
    for j in range(n//2+1):
        b=R(r)*(C(2*j)/n).exp_pi_i()
        val=evaluate(table,b,N)
        p=[b**k*(1 if j in (0,n//2) else 2)/n for k in range(6,-1,-1)]
        for key,vec in val.items():
            for i,a in enumerate(vec):
                for k,z in enumerate(p):
                    out[key][i][k]+=(a*z).real
        if j%4==0:print(n,j,round(time.perf_counter()-start,2),flush=True)
    return out

def encode(groups,lo,hi):
    result={}
    def fmt(w):
        assert w.is_finite()
        return w.mid().str(27,radius=False)
    def pair(V):
        return {k:list(map(fmt,t)) for k,t in zip(('M0','M1'),V)}
    def compare(x,y):
        return max(float(abs(a-b)/(1+abs(b))) for X,Y in zip(x,y) for a,b in zip(X,Y))
    for g in ('v20cl','mass13','other34','all58'):
        selected={i:(e,T)for i,e,T in groups if g=='all58' or g==kind(e)}
        rows={i:dict(masks=e,records=len(T),values={}) for i,(e,T) in selected.items()}
        totals=defaultdict(lambda:[[R(0)]*7 for _ in range(2)])
        diff=0
        for (i,c),v in hi.items():
            if i not in selected: continue
            if g!='all58':rows[i]['values'][c]=pair(v)
            for j,L in enumerate(v):
                for k,u in enumerate(L):totals[c][j][k]+=u
            diff=max(diff,compare(lo[i,c],v))
        result[g]=dict(count=len(selected),records=sum(len(t) for e,t in selected.values()),
                       max_scaled_shift=diff,values={c:pair(t) for c,t in totals.items()})
        if g!='all58':result[g]['groups']=rows
    return result

if __name__=='__main__':
    start=time.perf_counter()
    ctx.prec=215
    groups=list(read())
    assert len(groups)==58
    tab=collect(groups)
    settings=[(16,'.023',86),(22,'.016',112)]
    lo,hi=[circle(tab,*s) for s in settings]
    record=dict(scope='Bare RR. Both detectors in the quartet, integrated over z before Laurent expansion. Not open-interval finite-part moments.',
                b='-epsilon',powers=list(range(-6,1)),configs=settings,
                results=encode(groups,lo,hi))
    print('elapsed',time.perf_counter()-start,record['results']['all58'])
    (root/'results/v20master_rr.json').write_text(
        json.dumps(record,indent=1)+'\n',encoding='utf8')
