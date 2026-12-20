"""Back-to-back y^0: leading joint pole of the unrenormalized RR Mellin transform."""
from v20backgamma import *
from v20rjoin import COLORS
from math import comb
from itertools import groupby
import hashlib
def qval(x):
    return Q(str(x)) if not isinstance(x,Q)else x
def collect(basefile='backgamma_',more=None):
    records=[];miss=set();hashes={}
    for s in ('5_0_330','5_330_470','5_470_630'):
        f=basefile+s
        t=load(f)
        hashes[f]=hashlib.sha256((results/('v20'+f+'.json')).read_bytes()).hexdigest()
        assert t['seeds']==[101,211]
        records.extend(t['rows'])
        miss.update((i,tuple(r))for i,r in t['missing'])
    assert len(records)==2681
    assert miss=={(i,tuple(r))for i,r,j in load('backbeta_exc')}
    if more is not None:
        for row in more:
            i,r,cols,values=row
            assert len(values)==2
            miss.remove((i,tuple(r)));records.append(row)
    return sorted(records),miss,hashes
def sum_all(more=None):
    rows,miss,hashes=collect(more=more)
    fam=list(geometries('mellin','RR'));a=degrees('RR')
    tasks=Counter();changes=Counter()
    grouped=[defaultdict(Q),defaultdict(Q)]
    family=[]
    for i,seq in groupby(rows,lambda x:x[0]):
        e,M,V=fam[i]
        V=np.array(V)
        S=np.array(a[i][1])
        pull=None
        part=[defaultdict(Q),defaultdict(Q)]
        for q,r,cols,v in seq:
            if not any(v):continue
            if len(r)>5 and pull is None:
                pull=Pull(V,base('RR',e,M))
            if len(r)==5:
                b=[j for j in range(V.shape[1])if j not in cols]
                val=abs(int(fmpz_mat(V[r][:,b].tolist()).det()))
                assert val
                W={tuple(sorted((int(V[j,2]),int(S[j]))for j in r)):val}
            else:
                W=weight(V,S,r,cols,pull,2)
            # G3(0)=1/2. Multiply the homogeneous rational coefficient by all cone weights.
            for z,l in enumerate(v):
                for c,o,t in l:
                    val=qval(t)
                    assert not o or not val
                    for key,n in W.items():part[z][c,key]+=n*val/2
            changes[v[0]!=v[1]]+=1
        def decompose(p):
            d=defaultdict(Q)
            for(c,key),x in p.items():
                for (m,j),v in partial_one(key).items():
                    d[c,int(m),j]+=x*v
            return {a:b for a,b in d.items()if b}
        d,h=map(decompose,part)
        if d!=h:tasks[i]+=1
        for b0,pi in zip(grouped,part):
            for k,v in pi.items():b0[k]+=v
        family.append([i,[[c,m,j,str(t)]for(c,m,j),t in sorted(d.items())]])
    def pack(g):
        u=defaultdict(Q);v=defaultdict(Q);z=defaultdict(Q)
        for (c,key),x in g.items():
            if not x:continue
            for (m,j),w in partial_one(key).items():
                assert int(m)==m
                u[c,int(m),j]+=w*x
            for(m,j),w in partial_one(key+((-1,1),)).items():
                v[c,int(m),j]+=w*x
            z[c]+=x*expand_one(key,0)
        def jlist(a):return [[COLORS[c],m,j,str(x)]for(c,m,j),x in sorted(a.items())if x]
        y=defaultdict(Q)
        for(c,m,j),t in v.items():
            y[c]+=t*Q(-m)**(6-j)*comb(5,j-1)
        return dict(shifted=jlist(u),raw=jlist(v),
               log_raw=[[COLORS[c],m,j-1,str(x*(-1)**(j-1)/factorial(j-1))]for(c,m,j),x in sorted(v.items())if x],
               lambda_b0={COLORS[c]:str(x)for c,x in z.items()if x},
               direct_b0={COLORS[c]:str(x)for c,x in y.items()if x})
    u,h=map(pack,grouped)
    return dict(scope='NLP, x=(1-z)/z, H=z^3 E. delta=2-alpha. M=integral x^delta H dlog x. raw=t^-6, shifted=t^-5 of (delta+b)M. log_raw=[colour,m,j,[b^(j-5)] log(x)^j x^(mb)].',
       sha256=hashes,missing=[[i,list(r)]for i,r in sorted(miss)],complete=not miss and not tasks,
       seeds=[101,211],individual_changes=changes[True],family_delta=sorted(tasks),
       projection1=u,projection2=h,by_family=family)
def extra():
    cols={(x['i'],tuple(x['r'])):x['cols']for x in head5()}
    d=load('backexc');a=[]
    for x,y in zip(d['101'],d['211'],strict=True):
        i=x['i'];r=tuple(x['r'])
        assert (i,r)==(y['i'],tuple(y['r']))
        rows=[]
        for h in (x,y):
            rows.append([[int(c),int(k),v]for c,w in h['b'].items()for k,v in w.items()if qval(v)])
        a.append([i,list(r),cols[i,r],rows])
    assert len(a)==37
    return a
def final():
    x=sum_all(extra())
    x['sha256']['backexc']=hashlib.sha256((results/'v20backexc.json').read_bytes()).hexdigest()
    assert not x['family_delta']and x['projection1']==x['projection2']and x['complete'],x['family_delta']
    return x
if __name__=='__main__':
    x=final()
    (results/'v20backrr_join.json').write_text(json.dumps(x,indent=1)+'\n',encoding='utf8')
    print(len(x['missing']),len(x['family_delta']),x['family_delta'])
    print(x['projection1']['log_raw'])
