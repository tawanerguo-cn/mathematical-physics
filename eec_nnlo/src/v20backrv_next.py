"""Second highest homogeneous LP pole with full linear Mellin prefactor."""
from v20backrv_lead import *
from v20backrv_extra import evaluate
from v20backweight import partial_one
from math import factorial
import v20backrv_lead as lead
from v20backrv_join import tolist

def path_next(a,b):
    return filename('lp5_%s_%s.jsonl.gz'%(a,b))
def weighted5(lo,hi):
    p=path_next(lo,hi)
    if not p.exists():
        tmp=p.with_suffix('.part')
        lead.project=adjoint
        save_lines(tmp,(obj for obj in leadstream(-1,5,lo,hi)if obj['d']==5))
        tmp.replace(p)
    S=degrees('RV');t=time.perf_counter()
    F=[];q0=-1;table=[];count=Counter()
    with gzip.open(p,'rt',encoding='utf8')as file:
        for line in file:
            obj=json.loads(line)
            i,d,r,A,cols,R=parts(obj)
            if i!=q0:f,V=mfamily('RV',i);s=np.array(S[i][1]);q0=i
            pair=pack(obj,V,s)
            count['retained']+=1
            if pair is None:
                count['extra']+=1
                pair=[None,[evaluate(obj,seed,lower=1)for seed in (101,211)]]
                if None in pair[1]:
                    F.append([i,r]);continue
            t1,t2=pair[1]
            if t1!=t2:count['different']+=1
            if not any(pair[1]):continue
            count['active']+=1
            table.append([i,r,cols,[[[c,j,str(q)]for(c,j),q in sorted(A.items())if q]for A in pair[1]]])
            if len(table)%200==0:print('done',i,count,round(time.perf_counter()-t,2),flush=True)
    print('finish',lo,hi,count,'failed',len(F),F[:6],round(time.perf_counter()-t,2),flush=True)
    obj=dict(rows=table,failed=F,profile=count)
    filename('lp5int_%s_%s.json.gz'%(lo,hi)).write_bytes(gzip.compress(json.dumps(obj,separators=(',',':')).encode(),mtime=0))
    return obj

def combine_next(bounds,recheck=False):
    in0=json.loads(filename('lead.json').read_text(encoding='utf8'));assert in0['complete']
    S=degrees('RV');out=[defaultdict(Q),defaultdict(Q)];bad=[];miss=[]
    for lo,hi in zip(bounds,bounds[1:]):
        y=json.loads(gzip.decompress(filename('lp5int_%s_%s.json.gz'%(lo,hi)).read_bytes()))
        miss.extend(y['failed'])
        for i,group in groupby(y['rows'],key=itemgetter(0)):
            f,V=mfamily('RV',i);s=np.array(S[i][1]);pull=None
            per=[defaultdict(Q),defaultdict(Q)]
            for _,r,cols,pair in group:
                if len(r)==5:
                    j=[j for j in range(V.shape[1])if j not in cols]
                    k=abs(int(fmpz_mat(V[r][:,j].tolist()).det()))
                    W={tuple(sorted((int(V[j,1]),int(s[j]))for j in r)):k}
                else:
                    if pull is None:pull=Pull(V,f.P)
                    W=weight(V,s,r,cols,pull,1,5)
                for seed,entry in enumerate(pair):
                    for c,j,v in entry:
                        if j!=(-1 if recheck else 0):continue
                        for (m,k),a in partial(W).items():per[seed][c,int(m),k]+=a*Q(v)/3
            if per[0]!=per[1]:bad.append(i)
            for T,P in zip(out,per):
                for key,val in P.items():T[key]+=val
    if recheck:
        rows=[[[COLORS[c],m,k-1,str(v*(-1)**(k-1)/factorial(k-1))]for (c,m,k),v in sorted(T.items())if v]for T in out]
        print(rows[0],bad,miss)
        assert rows[0]==rows[1]==in0['log'] and not bad and not miss
        return rows
    # Multiplication by -(43 B+11 D)/6; D=(D+m B)-m B.
    for T in out:
        for name,m,j,x in in0['log']:
            c=COLORS.index(name)
            q=Q(x)*(-1)**j*factorial(j)
            T[c,m,j+1]+=q*Q(11*m-43,6)
            T[c,m,j]-=q*Q(11,6)
    for T in out:
        # The leading LP result has no j=0 term in log x.
        assert not any(v for (c,m,k),v in T.items()if k<=0)
    logs=[[[COLORS[c],m,k-1,str(v*(-1)**(k-1)/factorial(k-1))]for (c,m,k),v in sorted(T.items())if v]for T in out]
    obj=dict(scope='H=z^3 RV. Coefficient [b^(j-4)] of x^(-1+m*b) log(x)^j at LP, x=(1-z)/z. Born.',
             log=logs[0],other=logs[1],family_delta=bad,failed=miss,
             complete=not bad and not miss and logs[0]==logs[1])
    filename('next.json').write_text(json.dumps(obj,indent=1)+'\n',encoding='utf8')
    print('LP5',logs[0],bad,miss)
    return obj
if __name__=='__main__':
    guard(870)
    args=sys.argv[1:]
    if args[0]=='combine':combine_next(list(map(int,args[1:])))
    else:weighted5(*map(int,args))
