"""Independent LP, top homogeneous Mellin moments in RR."""
from v20backrr_join import *
from v20backgamma import pack as integrate
def leading():
    a=degrees('RR');fam=list(geometries('mellin','RR'))
    p=resfile=results/'v20backjet_-1_6_6_6_0_630.jsonl.gz'
    out=defaultdict(Q);blocks=0;faces=0;active=0
    with gzip.open(p,'rb')as f:
        for q,seq in groupby(map(json.loads,f),lambda x:x['i']):
            blocks+=1
            e,M,V=fam[q]
            V=np.array(V);S=np.array(a[q][1])
            pull=Pull(V,base('RR',e,M))
            for x in seq:
                faces+=1
                W=weight(V,S,x['r'],x['cols'],pull,2,d=6)
                ans=integrate(x,V,S)
                if ans is None:raise ArithmeticError((q,x['r']))
                j,l=ans[1]
                assert j==l and all(o==0 for c,o in j)
                if j:active+=1
                for (c,o),v in j.items():
                    for (m,k),w in partial(W).items():
                        out[c,int(m),k]+=w*v/6
    a=[[COLORS[c],m,j-1,str(u*(-1)**(j-1)/factorial(j-1))]for (c,m,j),u in sorted(out.items())if u]
    return dict(scope='H=z^3 RR. Coefficient [b^(j-5)] of x^(-1+m*b) log(x)^j, x=(1-z)/z. Born.',
                source_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),families=blocks,faces=faces,active=active,log=a)
if __name__=='__main__':
    out=leading()
    print(out)
    (results/'v20backrr_lead.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
