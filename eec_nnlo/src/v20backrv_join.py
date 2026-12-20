"""Bare RV leading homogeneous NLP Mellin resonance in the measured x chart."""
from v20backrv_sum import *
from v20backweight import partial_one,expand_one
from v20rjoin import COLORS
from itertools import groupby
from hashlib import sha256

def tolist(T):
    return [[COLORS[c],m,j,str(x)]for(c,m,j),x in sorted(T.items())if x]
def table(W):
    moved=defaultdict(Q);raw=defaultdict(Q);L=defaultdict(Q);A=defaultdict(Q)
    for(c,key),x in W.items():
        if not x:continue
        for (m,j),v in partial_one(key).items():moved[c,int(m),j]+=x*v
        for (m,j),v in partial_one(key+((-1,1),)).items():raw[c,int(m),j]+=x*v
        L[c]+=x*expand_one(key,0)
    for(c,m,j),x in raw.items():A[c]+=x*Q(-m)**(6-j)*comb(5,j-1)
    def inverse(T):
        return [[COLORS[c],m,j-1,str(x*(-1)**(j-1)/factorial(j-1))]for(c,m,j),x in sorted(T.items())if x]
    return dict(shifted=tolist(moved),raw=tolist(raw),log_raw=inverse(raw),
                lambda_b0={COLORS[c]:str(x)for c,x in L.items()if x},
                direct_b0={COLORS[c]:str(x)for c,x in A.items()if x})
def packall(limit=1016):
    S=degrees('RV');families=[];miss=[];bad=[];covered=[];hashes={}
    total=[defaultdict(Q),defaultdict(Q)];ct=Counter()
    for a,b in zip(bounds,bounds[1:]):
        if b>limit:break
        src=data(a,b)
        for pat in ('int_%s_%s_5_5.json.gz','extra_%s_%s.json'):
            p=filename(pat%(a,b))
            if p.exists():hashes[p.name]=sha256(p.read_bytes()).hexdigest()
        miss.extend(src['failed'])
        covered.append([a,b,src['records']])
        for i,rows in groupby(sorted(src['rows']),key=lambda r:r[0]):
            f,V=mfamily('RV',i);s=np.array(S[i][1]);pull=None
            per=[defaultdict(Q),defaultdict(Q)]
            for _,r,cols,pair in rows:
                if not any(pair):continue
                if len(r)>5 and pull is None:pull=Pull(V,f.P)
                if len(r)==5:
                    j=[j for j in range(V.shape[1])if j not in cols]
                    k=abs(int(fmpz_mat(V[r][:,j].tolist()).det()))
                    assert k
                    W={tuple(sorted((int(V[j,1]),int(s[j]))for j in r)):k}
                else:W=weight(V,s,r,cols,pull,1,5)
                ct[pair[0]!=pair[1]]+=1
                for seed,T in enumerate(pair):
                    for c,j,q in T:
                        assert not j or not Q(q),(i,r,c,j,q)
                        for key,n in W.items():per[seed][c,key]+=Q(q)*n
            p,q=map(table,per)
            if p!=q:bad.append(i)
            for U,H in zip(total,per):
                for key,x in H.items():U[key]+=x
            families.append([i,[[COLORS.index(c),m,j,x]for c,m,j,x in p['shifted']]])
    U,V=map(table,total)
    if not bad:assert U==V
    return dict(scope='NLP, x=(1-z)/z, H=z^3 E. delta=2-alpha. M=integral x^delta H dlog x. raw=t^-6, shifted=t^-5 of (delta+b)M. log_raw=[colour,m,j,[b^(j-5)] log(x)^j x^(mb)].',
       complete=limit==1016 and not miss and not bad,seeds=[101,211],sha256=hashes,
       missing=miss,covered=covered,individual_changes=ct[True],family_delta=bad,
       projection1=U,projection2=V,by_family=families)
def run_join(limit=1016):
    ans=packall(limit)
    print('limit',limit,'missing',len(ans['missing']),'changes',ans['individual_changes'],'bad',ans['family_delta'])
    print(ans['projection1'])
    if limit==1016:
        assert ans['complete']
    filename('join.json' if limit==1016 else 'part_%s.json'%limit).write_text(json.dumps(ans,indent=1)+'\n',encoding='utf8')
    return ans
if __name__=='__main__':
    guard(860)
    run_join(*map(int,sys.argv[1:]))
